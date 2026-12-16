//! libdeflate 多成员 gzip 流式读取器（R5：压缩侧输入 inflate 加速）。
//!
//! 动机：输入 `.fq.gz` 的解压原为 flate2（miniz_oxide）`MultiGzDecoder`，实测含 I/O ~240MB/s、
//! 串行，占压缩 "other" 相的 33–60%（531MB 合成输入 read 相 2.2s，1GiB 外推 ~4.4s，
//! 是大文件 wall 的增长主项）。libdeflater（已在依赖，R3 压缩侧在用）gzip one-shot 实测
//! ≈510MB/s（~2.1×）。
//!
//! 语义（examples/r5_probe 实测，2026-12-15）：`Decompressor::gzip_decompress` = **单成员
//! one-shot**——只解缓冲区的第一个成员、无跨调用状态、同实例可复用；不返回压缩消耗量。
//! 故本读取器：窗口累积 + 每成员 one-shot + **trailer 扫描定界**——成员尾 8 字节 =
//! crc32(成员输出) ‖ ISIZE(输出长 mod 2^32)，小端；扫描只匹配 ISIZE 4B（crc 半份不复算，
//! libdeflate Ok 隐含内部校验已过），正向最早匹配 + gzip 魔数（0x1f 0x8b）或窗尾校验
//! （假阳性 ≈2^-48/位置）。
//!
//! 未完成成员按**窗口 ×8 倍增**补料从头重试（one-shot 无状态、幂等；每轮读
//! 7×window.len()，窗口 ×8）：总重解压上限 ≈8/7× 成员（≈1.14×，原 ×2 倍增为 ≈2×）。
//!
//! 内存特性：window = 当前成员压缩字节（+ 预读超额 <7× 成员，受文件余量约束），
//! plain = 当前成员输出（兼复用的解压缓冲，容量 = 历史最大 cap）。
//! 多成员文件（拼接 FASTQ / pigz 产物，成员 ~17–64MB）有界；**单成员巨文件**峰值
//! ≈压缩量（window 受文件自身约束；Vec 容量余量 ≤2×）+ 成员输出——遗留观察项
//! （BgzfReader 同族，但 BGZF 成员天然 ≤64KB 有界）。

use std::io::{Read, Result as IoResult};

/// libdeflate 多成员 gzip 流式读取器（`Read` 适配，语义对齐 flate2 `MultiGzDecoder`）。
pub struct LibdefGzReader<R: Read> {
    inner: R,
    window: Vec<u8>, // 未消费的压缩字节（自当前成员起点）
    plain: Vec<u8>,  // 已解压的当前成员输出，待输出
    ppos: usize,
    dec: libdeflater::Decompressor,
    eof: bool,
    prev_out: usize, // 上次成功成员的输出长度（out 容量估算 hint，免窗口超读导致的过配）
}

impl<R: Read> LibdefGzReader<R> {
    pub fn new(inner: R) -> Self {
        LibdefGzReader {
            inner,
            window: Vec::new(),
            plain: Vec::new(),
            ppos: 0,
            dec: libdeflater::Decompressor::new(),
            eof: false,
            prev_out: 0,
        }
    }

    /// 取下一完整成员：one-shot 解压 + trailer 定界。成员未完成则按窗口几何增读取、
    /// 从头重试（无状态、幂等）。流尽而窗口非空 = 截断。
    fn fetch_member(&mut self) -> IoResult<()> {
        let mut chunk = vec![0u8; 1 << 16];
        // 输出缓冲复用：此刻 plain 必为空（容量保留）——mem::take 与 self 拆离，避开
        // window/dec/plain 同属 self 的借用冲突。resize 只清新增区域；libdeflater 只写
        // out[..n]、消费只读 out[..n]，其余区域不被读（故无需 unsafe set_len）。成功后
        // truncate(n) 直接作为新 plain 放回——零拷贝，替代原先整成员 to_vec。
        let mut out = std::mem::take(&mut self.plain);
        loop {
            // out 容量估算：有上次成员输出的 hint 时按 hint×1.25（下限 1MB）——窗口含
            // ×8 超读时 window×4 会过配到数百 MB（resize 全清零 + fresh 页错误，实测
            // ~0.3s/成员，预取管线中放大成 memset 风暴）；首次（无 hint）退回 window×4
            // （高压缩比形态：输出 ≫ 窗口，如 10MB 全零 → 30KB）。不足再 ×2 重试。
            let mut cap = if self.prev_out > 0 {
                (self.prev_out + self.prev_out / 4).max(1 << 20)
            } else {
                (self.window.len() * 4).max(1 << 20)
            };
            loop {
                if out.len() < cap {
                    out.resize(cap, 0); // 容量不足则重分配；只清新增区域
                }
                match self.dec.gzip_decompress(&self.window, &mut out) {
                    Ok(n) if n < cap => {
                        let end = self.find_member_end(&out[..n])?;
                        out.truncate(n);
                        self.prev_out = n;
                        self.plain = out; // 零拷贝放回（容量跨成员保留）
                        self.ppos = 0;
                        self.window.drain(..end);
                        return Ok(());
                    }
                    Ok(_) => cap *= 2,
                    Err(libdeflater::DecompressionError::InsufficientSpace) => cap *= 2,
                    Err(libdeflater::DecompressionError::BadData) => break,
                }
            }
            if self.window.is_empty() {
                let n = self.inner.read(&mut chunk)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(());
                }
                self.window.extend_from_slice(&chunk[..n]);
                continue;
            }
            // 窗口 ×8 倍增补料：每轮读 7×window.len()（窗口 ×8）。总重解压上限
            // ≈8/7× 成员（≈1.14×，原"每轮读 window.len()"×2 倍增的 ≈2×）。空窗首次
            // 尝试仍 64KB。注意：InsufficientSpace/n==cap 的 out 扩容仍 ×2——out 是
            // 输出缓冲，与补料倍率无关。
            chunk.resize((self.window.len() * 7).max(1 << 16), 0);
            let n = self.inner.read(&mut chunk)?;
            if n == 0 {
                self.eof = true;
                return Err(std::io::Error::other("gzip 流提前结束（截断）"));
            }
            self.window.extend_from_slice(&chunk[..n]);
        }
    }

    /// 取下一完整成员（成员级 API，供后续多成员并行等用途）：fetch_member 后
    /// `mem::take` 整块返回——零拷贝（注意：会随迁 plain 的复用容量，调用方应整块持有/
    /// 释放；预取管线走 `Read` 路径而非此 API，plain 复用不受影响）。
    /// 流尽 → `Ok(None)`；空成员 → `Some(空 vec)`（eof 标志区分 None）；截断/损坏 → `Err`。
    pub fn next_member(&mut self) -> IoResult<Option<Vec<u8>>> {
        self.fetch_member()?;
        if self.eof {
            return Ok(None);
        }
        Ok(Some(std::mem::take(&mut self.plain)))
    }

    /// 成员尾 = trailer（crc32 ‖ ISIZE，小端）之后的位置。自窗口头部**正向**扫描取首个
    /// 匹配：第一个满足「w[p..p+4] = ISIZE（u32 LE，= out.len() as u32）且（p+4 == w.len()
    /// 窗尾，或其后两字节为 gzip 魔数 0x1f 0x8b）」的位置，成员尾 = p+4（ISIZE 占 trailer
    /// 末 4 字节）。匹配串只取 ISIZE 4B、不再复算 crc32(out)：libdeflate `gzip_decompress`
    /// 返回 Ok 已隐含成员 crc/ISIZE 的内部校验通过，扫描再算是第二份冗余校验。假阳性 =
    /// ISIZE(32 位) + 魔数(16 位) ≈2^-48/位置，141MB 窗口（~1.4×10^8 位置）期望 <5×10^-7，
    /// 可忽略。为何不用反向（尾→头）取首中：×8 超读的窗口可能含**完整**的后续成员，而
    /// 后续成员与本成员同 ISIZE 时（同内容，或等长不同内容——cat 同一文件 / 等长分块，
    /// big_mouse 实测 8 成员字节相同）ISIZE 亦相同——反向首中会把后续成员的尾误当本成员
    /// 的尾，整吞成员（实测仅 2/8 成员存活）。正向首中 = 最早匹配，对重复 ISIZE 不变。
    fn find_member_end(&self, out: &[u8]) -> IoResult<usize> {
        let isize32 = out.len() as u32;
        let w = &self.window;
        if w.len() < 8 {
            return Err(std::io::Error::other("gzip 成员过短（损坏？）"));
        }
        let mut p = 0;
        while p + 4 <= w.len() {
            if u32::from_le_bytes(w[p..p + 4].try_into().unwrap()) == isize32 {
                if p + 4 == w.len() || (w[p + 4] == 0x1f && p + 5 < w.len() && w[p + 5] == 0x8b) {
                    return Ok(p + 4);
                }
            }
            p += 1;
        }
        Err(std::io::Error::other("gzip 成员尾未找到（损坏？）"))
    }
}

impl<R: Read> Read for LibdefGzReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> IoResult<usize> {
        loop {
            if self.ppos < self.plain.len() {
                let n = (self.plain.len() - self.ppos).min(buf.len());
                buf[..n].copy_from_slice(&self.plain[self.ppos..self.ppos + n]);
                self.ppos += n;
                if self.ppos == self.plain.len() {
                    self.plain.clear();
                    self.ppos = 0;
                }
                return Ok(n);
            }
            if self.eof {
                return Ok(0);
            }
            self.fetch_member()?;
        }
    }
}

/// 预取包装：后台线程把 [`LibdefGzReader`] 的输出按 **4MB 分块**推入深度 16 的通道，
/// 主线程经 `Read` 消费；消费完的块经**回程缓冲池**送还后台线程复用——全程稳态零大块
/// 分配/清零（首版按成员粒度传递时，每个成员都是 fresh 数百 MB 缓冲，memset + 页错误
/// 风暴实测拖慢后台 ~0.7s，预取完全跟不上消费，wall 退化为串行和）。
///
/// 动机：压缩主循环的 flush（并行编码+写，big_mouse 实测 ≈1.6–2.9s）期间串行 inflate
/// 闲置；重叠后主循环的"read 相"≈ memcpy（几十 ms），收益体现在 wall 下降。
///
/// 内存界：通道 16×4MB + 回程池 16×4MB + 后台手中 4MB ≈ 132MB in-flight，另加
/// [`LibdefGzReader`] 内部的 window（压缩字节，含 ×8 超读）与 plain（单成员输出）。
///
/// 块粒度（4MB）而非成员粒度的取舍：块传输使 [`LibdefGzReader`] 走 `Read` 路径、
/// plain 缓冲复用保持完整（容量跨成员保留）；成员粒度则须 take 走 plain，破坏复用。
///
/// stdin 语义：后台线程会按主循环提前的节奏消费 stdin——数据总量不变，管道上游只会
/// 更早被读完，可接受。
///
/// Drop 安全：两个 Receiver drop 后，后台线程下一次 `send` 返回 Err 即自行退出；
/// JoinHandle detach 不 join——无泄漏：线程仅有的阻塞点是 `inner.read`（文件/stdin，
/// 必然返回或随进程退出）与 `send`（通道满时阻塞，但主线程消费即排空；Receiver 在则
/// send 最终成功、不在则立即 Err）。
pub struct PrefetchGzReader {
    rx: std::sync::mpsc::Receiver<std::io::Result<(Vec<u8>, usize)>>,
    pool_tx: std::sync::mpsc::SyncSender<Vec<u8>>, // 回程池：消费完的 4MB 块还后台复用
    cur: Vec<u8>,    // 当前块缓冲（容量 4MB，来自池或 fresh）
    cur_len: usize,  // 当前块有效字节数（尾块 < 4MB）
    pos: usize,      // 消费位置
    err: Option<std::io::Error>, // 粘性错误：截断/损坏后每次 read 都返回同一错误（不误判 EOF）
}

/// 预取块大小：4MB。主循环填 16MB vblock 缓冲 = 4 次 recv/memcpy，开销可忽略；
/// 池深度 16 → in-flight 64MB×2（通道+池），背压充分且内存有界。
const PREFETCH_CHUNK: usize = 4 << 20;

impl PrefetchGzReader {
    /// 派生后台预取线程：循环「取池缓冲（无则 fresh 4MB）→ `reader.read` → send 块」。
    /// `Ok(0)`（流尽）或 `Err`（截断/损坏，Err 亦走通道）→ 线程退出。
    pub fn new<R: Read + Send + 'static>(inner: R) -> Self {
        let (tx, rx) = std::sync::mpsc::sync_channel(16);
        let (pool_tx, pool_rx) = std::sync::mpsc::sync_channel::<Vec<u8>>(16);
        std::thread::spawn(move || {
            let mut reader = LibdefGzReader::new(inner);
            loop {
                let mut b = pool_rx
                    .try_recv()
                    .unwrap_or_else(|_| vec![0u8; PREFETCH_CHUNK]);
                match reader.read(&mut b) {
                    Ok(0) => break, // 流尽（Reader 语义：EOF）
                    Ok(n) => {
                        if tx.send(Ok((b, n))).is_err() {
                            break; // Receiver 已 drop → 退出（不 join，无泄漏）
                        }
                    }
                    Err(e) => {
                        let _ = tx.send(Err(e)); // Receiver 已 drop → 立即退出
                        break;
                    }
                }
            }
        });
        PrefetchGzReader {
            rx,
            pool_tx,
            cur: Vec::new(),
            cur_len: 0,
            pos: 0,
            err: None,
        }
    }
}

impl Read for PrefetchGzReader {
    fn read(&mut self, buf: &mut [u8]) -> IoResult<usize> {
        loop {
            if self.pos < self.cur_len {
                let n = (self.cur_len - self.pos).min(buf.len());
                buf[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
                self.pos += n;
                if self.pos == self.cur_len {
                    // 块消费完：还池复用（池满则丢弃），避免每块 fresh 分配。
                    // mem::take 取走整块（容量 4MB 随行），cur 置空待下一块。
                    let done = std::mem::take(&mut self.cur);
                    self.cur_len = 0;
                    self.pos = 0;
                    let _ = self.pool_tx.try_send(done);
                }
                return Ok(n);
            }
            if let Some(e) = &self.err {
                // 粘性错误：kind + 消息与首个错误一致（io::Error 非 Clone，重建）
                return Err(std::io::Error::new(e.kind(), e.to_string()));
            }
            match self.rx.recv() {
                Ok(Ok((b, n))) => {
                    self.cur = b;
                    self.cur_len = n;
                    self.pos = 0;
                }
                Ok(Err(e)) => {
                    let kind = e.kind();
                    let msg = e.to_string();
                    self.err = Some(e);
                    return Err(std::io::Error::new(kind, msg));
                }
                Err(_) => return Ok(0), // 通道关闭（线程退出）且无缓冲 → EOF
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read as _;

    /// libdeflate gzip 单成员 fixture。
    fn gz_member(data: &[u8]) -> Vec<u8> {
        let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
        let mut out = vec![0u8; c.gzip_compress_bound(data.len())];
        let n = c.gzip_compress(data, &mut out).unwrap();
        out.truncate(n);
        out
    }

    /// 高熵不可压 fixture（LCG 高位字节）：gzip 比 ≈1，成员压缩长可自由控制。
    fn noisy(n: usize, salt: u32) -> Vec<u8> {
        (0..n as u32)
            .map(|i| (i.wrapping_add(salt).wrapping_mul(2654435761) >> 24) as u8)
            .collect()
    }

    fn read_all<R: Read>(r: &mut R) -> Vec<u8> {
        let mut v = Vec::new();
        r.read_to_end(&mut v).unwrap();
        v
    }

    /// 构造 PrefetchGzReader（字节 → Cursor → 后台线程）。
    fn prefetch_of(stream: Vec<u8>) -> PrefetchGzReader {
        PrefetchGzReader::new(std::io::Cursor::new(stream))
    }

    #[test]
    fn single_member_roundtrip() {
        let data: Vec<u8> = (0..200_000u32).map(|i| (i % 251) as u8).collect();
        let mut stream = gz_member(&data);
        stream.extend_from_slice(&gz_member(&data)); // 顺带验证 drain 后复用
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        let mut want = data.clone();
        want.extend_from_slice(&data);
        assert_eq!(got, want);
    }

    #[test]
    fn multi_member_order() {
        let a: Vec<u8> = (0..70_000u32).map(|i| (i % 7) as u8).collect();
        let b: Vec<u8> = (0..50_000u32).map(|i| (i % 13) as u8).collect();
        let mut stream = gz_member(&a);
        stream.extend_from_slice(&gz_member(&b));
        stream.extend_from_slice(&gz_member(&a));
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        let mut want = a.clone();
        want.extend_from_slice(&b);
        want.extend_from_slice(&a);
        assert_eq!(got, want);
    }

    #[test]
    fn truncated_stream_errors() {
        let data: Vec<u8> = (0..100_000u32).map(|i| (i % 29) as u8).collect();
        let mut stream = gz_member(&data);
        stream.extend_from_slice(&gz_member(&data));
        let cut = stream.len() - 5; // 末成员切掉 5 字节
        stream.truncate(cut);
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let mut v = Vec::new();
        let res = r.read_to_end(&mut v);
        assert!(res.is_err(), "截断流应报错，实得 {} B", v.len());
    }

    #[test]
    fn high_ratio_member_grows_out() {
        // 10MB 全零：gzip 后 ~30KB，输出/窗口 ≫ 4 → 触发 out 扩容重试路径
        let data = vec![0u8; 10 << 20];
        let stream = gz_member(&data);
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        assert_eq!(got, data);
    }

    #[test]
    fn deep_overread_identical_next_member() {
        // ×8 补料 + 深超读：成员 1 压缩长 > 首窗（多轮补料），窗口超读覆盖**完整**的
        // 成员 2——且成员 2 与成员 1 字节相同（cat 同一文件的形态），trailer 随之相同：
        // 正向取最早匹配必停在成员 1 的尾；drain 后成员 2 完整留存并正确解压。
        let a = noisy(1_500_000, 1);
        let mut stream = gz_member(&a);
        stream.extend_from_slice(&gz_member(&a)); // 第二成员紧随，内容相同
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        let mut want = a.clone();
        want.extend_from_slice(&a);
        assert_eq!(got, want);
    }

    #[test]
    fn deep_overread_distinct_next_member() {
        // 同样的深超读形态，成员 2 内容不同：钉住「超读不误判成员尾、drain 留存成员
        // 2、成员 2 正确解压」（trailer 不重复时魔数/窗尾校验照常工作）。
        let a = noisy(1_500_000, 1);
        let b = noisy(1_200_000, 2);
        let mut stream = gz_member(&a);
        stream.extend_from_slice(&gz_member(&b));
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        let mut want = a.clone();
        want.extend_from_slice(&b);
        assert_eq!(got, want);
    }

    #[test]
    fn deep_overread_same_isize_next_member() {
        // 同 ISIZE 不同内容（等长不同内容的相邻成员，如等长分块）：ISIZE-only 匹配下
        // 成员 2 的 ISIZE 与成员 1 重复（crc 半份已不再复算，无第二道防线）——正向
        // 最早匹配须停在成员 1 的尾，drain 与成员 2 解压均正确。
        let a = noisy(1_500_000, 1);
        let b = noisy(1_500_000, 2); // 同长 → 同 ISIZE；异 salt → 内容不同
        let mut stream = gz_member(&a);
        stream.extend_from_slice(&gz_member(&b));
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        let mut want = a.clone();
        want.extend_from_slice(&b);
        assert_eq!(got, want);
    }

    #[test]
    fn empty_member_roundtrip() {
        let stream = gz_member(&[]);
        let mut r = LibdefGzReader::new(std::io::Cursor::new(stream));
        let got = read_all(&mut r);
        assert!(got.is_empty());
    }

    #[test]
    fn empty_stream_is_eof() {
        let mut r = LibdefGzReader::new(std::io::Cursor::new(Vec::new()));
        let mut buf = [0u8; 16];
        assert_eq!(r.read(&mut buf).unwrap(), 0);
    }

    #[test]
    fn matches_flate2_multi_gz() {
        // 与 flate2 MultiGzDecoder 的等价性（同 fixture 双解一致）
        let a: Vec<u8> = (0..150_000u32).map(|i| (i * 31 % 253) as u8).collect();
        let b: Vec<u8> = (0..80_000u32).map(|i| (i % 97) as u8).collect();
        let mut stream = gz_member(&a);
        stream.extend_from_slice(&gz_member(&b));
        let mut r1 = LibdefGzReader::new(std::io::Cursor::new(stream.clone()));
        let mut r2 = flate2::read::MultiGzDecoder::new(std::io::Cursor::new(stream));
        let mut v1 = Vec::new();
        let mut v2 = Vec::new();
        r1.read_to_end(&mut v1).unwrap();
        r2.read_to_end(&mut v2).unwrap();
        assert_eq!(v1, v2);
    }

    // ------------------------- PrefetchGzReader -------------------------

    #[test]
    fn prefetch_multi_member_order() {
        // 多成员 roundtrip：后台线程逐成员推送、主线程按序消费（a, b, a 顺序不错乱）。
        let a: Vec<u8> = (0..70_000u32).map(|i| (i % 7) as u8).collect();
        let b: Vec<u8> = (0..50_000u32).map(|i| (i % 13) as u8).collect();
        let mut stream = gz_member(&a);
        stream.extend_from_slice(&gz_member(&b));
        stream.extend_from_slice(&gz_member(&a));
        let mut r = prefetch_of(stream);
        let got = read_all(&mut r);
        let mut want = a.clone();
        want.extend_from_slice(&b);
        want.extend_from_slice(&a);
        assert_eq!(got, want);
    }

    #[test]
    fn prefetch_truncated_stream_errors() {
        // 截断错误传播：后台线程 send(Err) → 主线程 read 得错误；后续 read 继续返回错误
        // （粘性，不误判 EOF）。
        let data: Vec<u8> = (0..100_000u32).map(|i| (i % 29) as u8).collect();
        let mut stream = gz_member(&data);
        stream.extend_from_slice(&gz_member(&data));
        stream.truncate(stream.len() - 5); // 末成员切掉 5 字节
        let mut r = prefetch_of(stream);
        let mut v = Vec::new();
        let res = r.read_to_end(&mut v);
        assert!(res.is_err(), "截断流应报错，实得 {} B", v.len());
        let mut buf = [0u8; 16];
        assert!(r.read(&mut buf).is_err(), "后续 read 应继续报错（粘性）");
    }

    #[test]
    fn prefetch_empty_stream_is_eof() {
        // 空流：后台线程不发成员即退出 → recv Disconnected → EOF（且粘滞）。
        let mut r = prefetch_of(Vec::new());
        let mut buf = [0u8; 16];
        assert_eq!(r.read(&mut buf).unwrap(), 0);
        assert_eq!(r.read(&mut buf).unwrap(), 0);
    }

    #[test]
    fn prefetch_single_member_large_buffer() {
        // 单成员大缓冲：5MB 高熵成员（4MB 整块 + 1MB 尾块，覆盖尾块路径），主线程 64KB
        // 分段消费——块经通道+回程池轮转、分段 memcpy，内容与顺序正确。
        let data = noisy(5_000_000, 1);
        let stream = gz_member(&data);
        let mut r = prefetch_of(stream);
        let mut got = Vec::new();
        let mut chunk = [0u8; 64 << 10];
        loop {
            let n = r.read(&mut chunk).unwrap();
            if n == 0 {
                break;
            }
            got.extend_from_slice(&chunk[..n]);
        }
        assert_eq!(got, data);
    }
}
