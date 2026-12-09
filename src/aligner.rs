//! 内置轻量比对器（seed & extend）——服务于 FASTQ 的参考差分编码（参考比对存位置）。
//!
//! 设计原则（借鉴 genozip "参考比对存位置"的思想，完全独立实现，不使用其代码）：
//! - **索引**：窗口 minimizer 采样（窗口 W 个连续 k-mer、步长 STRIDE），k-mer 取
//!   K=20 的规范编码（正/反补两条链取最小，40bit）；排序数组 + 重复过滤
//!   （命中数 > [`MAX_HITS`] 的 key 整体丢弃——重复区种子做不了可靠锚点，还撑爆索引）。
//! - **比对**：read 双链按同一规则取种子 → 查索引 → 按 (contig, 隐含起点) 聚类锚点 →
//!   最优簇做全读长 substitution 扩展。
//! - **v1 只支持替换**：含 indel/剪接的读扩展时错配率超阈值 → 无对齐结果，
//!   codec 层回退字面存储。codec 层对每条读自校验（参考编码 vs 字面编码取小者），
//!   因此对齐"错配率高"只会损失收益、不会损失正确性——无损性不依赖对齐质量。
//! - **完全确定**：同输入必同输出（排序 + 显式平手规则），压缩/解压两侧结果一致。
//!
//! 性能（v1，排序数组 + 二分）：人类基因组索引 ~7.7 亿条 ×16B ≈ 12GB、构建分钟级；
//! 150bp 读 ~60 次二分查找 ≈ 150μs/读/核。小参考（ORF 文库/扩增子，<100Mb）索引
//! 驻留缓存，快一个数量级。后续可换哈希表/最小化去重提速（见 PLAN 注记）。

use crate::error::{GzError, GzResult};
use crate::reference::Reference;
use rayon::prelude::*;
use std::fs::File;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

/// k-mer 长度（20 碱基 = 40bit 规范编码）
pub const K: usize = 20;
/// minimizer 窗口（连续 k-mer 个数）
pub const W: usize = 8;
/// 窗口步长（索引按每 STRIDE 个碱基一个窗口存条目）
pub const STRIDE: usize = 4;
/// 重复过滤阈值：命中数超过它的 minimizer key 整体丢弃
pub const MAX_HITS: usize = 16;
/// 索引磁盘缓存格式版本（Entry 布局或索引参数变更时 bump，旧缓存自动作废）
pub const CACHE_VERSION: u32 = 1;
const CACHE_MAGIC: [u8; 8] = *b"GRZRIDX\x01";
/// 错配率上限：mm ≤ max(2, n/4) 才接受对齐（v1 只支持替换）
pub const MM_DENOM: usize = 4;
/// split（gap）对齐：每段最短长度。太短的段无法可靠锚定（种子窗口跨度
/// K+W-1=27），且易与偶然命中混淆——启发式守卫值。
pub const MIN_SEG: usize = 32;
/// split（gap）对齐：最小 gap 长度。v1.1 起覆盖小 gap（缺失/deletion）：
/// 1bp 起——gap 对齐是 split 的同构特例（read 跳过参考 gap  bases），
/// blob 格式不变（intron 字段语义 = 跳过的参考碱基数，含缺失）。
/// 误检代价有界：codec 无损不依赖对齐质量，误检只损比率。
pub const MIN_GAP: usize = 1;
/// split 检测：每 contig 参与配对的候选簇上限（按种子数取前 N，限制配对组合数）
const MAX_SPLIT_CLUSTERS: usize = 8;
/// split 检测：l1 候选窗口过宽时的采样上限（超过则只取 lo/mid/hi 三个候选）
const MAX_SPLIT_WINDOW: usize = 64;

/// 碱基 → 2bit 码（A=0 C=1 G=2 T=3）；非 ACGT（含 N）→ None。
#[inline]
fn base2(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// 滚动维护正链与反补链的 k-mer 编码；规范值 = min(fwd, rc)。
///
/// 不变量：push 满 K 个碱基后，`fwd` = b0..b_{K-1} 的 2bit 编码（b0 最高位），
/// `rc` = comp(b_{K-1})..comp(b_0) 的编码（comp(b_{K-1}) 最高位）——即反补链编码。
#[derive(Clone, Copy)]
struct Roller {
    fwd: u64,
    rc: u64,
    mask: u64,
    top_shift: u32,
    n: usize,
}

impl Roller {
    fn new() -> Self {
        let mask = (1u64 << (2 * K)) - 1;
        Roller {
            fwd: 0,
            rc: 0,
            mask,
            top_shift: (2 * (K - 1)) as u32,
            n: 0,
        }
    }

    #[inline]
    fn push(&mut self, c: u64) {
        self.fwd = ((self.fwd << 2) | c) & self.mask;
        // rc 滚动：新碱基的补码进最高位，其余右移 2bit（最低位的 comp(b0) 被挤出）
        self.rc = (self.rc >> 2) | ((3 - c) << self.top_shift);
        self.n = (self.n + 1).min(K);
    }

    #[inline]
    fn ready(&self) -> bool {
        self.n == K
    }

    #[inline]
    fn canonical(&self) -> u64 {
        self.fwd.min(self.rc)
    }
}

/// 窗口 minimizer：窗口 [p, p+W) 内 k-mer 的最小规范值（平手取最小位置——确定性）。
/// 窗口跨度含非 ACGT 碱基 → None（索引起伏与 read 侧同规则，保证一致）。
fn window_minimizer(seq: &[u8], p: usize) -> Option<(u64, usize)> {
    let span = K + W - 1;
    if p + span > seq.len() {
        return None;
    }
    let mut roll = Roller::new();
    let mut best: Option<(u64, usize)> = None;
    for i in 0..span {
        let c = base2(seq[p + i])?;
        roll.push(c);
        if roll.ready() {
            let kmer_start = i + 1 - K; // 相对 p
            let canon = roll.canonical();
            if best.map_or(true, |(bv, _)| canon < bv) {
                best = Some((canon, p + kmer_start));
            }
        }
    }
    best
}

/// 索引条目：minimizer key + 参考位置。16B，按 key 排序存放。
/// `#[repr(C)]`：无填充、布局固定——磁盘缓存按原始字节读写（repr(C) + POD +
/// 全初始化字段，raw 字节转写的 soundness 前提全部满足）。
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Entry {
    pub key: u64,
    pub contig: u32,
    pub pos: u32,
}

/// minimizer 索引：排序数组，二分查找；重复 key 的命中数 ≤ [`MAX_HITS`]。
#[derive(Debug, Clone)]
pub struct RefIndex {
    entries: Vec<Entry>,
    /// contig 名 → 索引（与 [`Reference`] 的 contig 顺序一致）
    pub contig_names: Vec<String>,
    /// 参考内容摘要（缓存自校验：加载时与当前参考比对，防错用/防损坏）
    pub ref_digest: u64,
}

impl RefIndex {
    /// 构建索引（并行扫描 contig → 全局排序 → 重复过滤）。
    pub fn build(reference: &Reference) -> GzResult<RefIndex> {
        let per_contig: Vec<Vec<Entry>> = reference
            .contigs
            .par_iter()
            .enumerate()
            .map(|(ci, (_, seq))| {
                let mut v: Vec<Entry> = Vec::with_capacity(seq.len() / STRIDE + 1);
                let span = K + W - 1;
                let mut p = 0usize;
                while p + span <= seq.len() {
                    if let Some((key, pos)) = window_minimizer(seq, p) {
                        v.push(Entry {
                            key,
                            contig: ci as u32,
                            pos: pos as u32,
                        });
                    }
                    p += STRIDE;
                }
                v
            })
            .collect();

        let total: usize = per_contig.iter().map(|v| v.len()).sum();
        let mut entries: Vec<Entry> = Vec::with_capacity(total);
        for v in per_contig {
            entries.extend_from_slice(&v);
        }

        // 全局按 key 排序（rayon 并行排序，同输入同输出）
        entries.par_sort_unstable_by_key(|e| e.key);

        // 重复过滤：丢弃命中数 > MAX_HITS 的 run（原地压缩）
        let mut w = 0usize;
        let n = entries.len();
        let mut r = 0usize;
        while r < n {
            let key = entries[r].key;
            let mut run_end = r + 1;
            while run_end < n && entries[run_end].key == key {
                run_end += 1;
            }
            let run_len = run_end - r;
            if run_len <= MAX_HITS {
                if w != r {
                    entries.copy_within(r..run_end, w);
                }
                w += run_len;
            }
            r = run_end;
        }
        entries.truncate(w);

        Ok(RefIndex {
            entries,
            contig_names: reference.contigs.iter().map(|(n, _)| n.clone()).collect(),
            ref_digest: reference.digest(),
        })
    }

    // ------------------------- 索引磁盘缓存 -------------------------

    /// 缓存目录：`$XDG_CACHE_HOME/grz`，未设则 `~/.cache/grz`。
    fn cache_dir() -> Option<PathBuf> {
        let base = std::env::var_os("XDG_CACHE_HOME")
            .map(PathBuf::from)
            .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".cache")))?;
        Some(base.join("grz"))
    }

    /// 缓存文件路径：key = xxh3(参考摘要 ‖ 格式版本 ‖ 索引参数)。
    /// 参考不同 / 参数变更 / 格式升级 → 文件名不同，天然不会错命中。
    pub fn cache_path(reference: &Reference) -> Option<PathBuf> {
        let dir = Self::cache_dir()?;
        let mut h = xxhash_rust::xxh3::Xxh3::new();
        h.update(&reference.digest().to_le_bytes());
        h.update(&(CACHE_VERSION as u64).to_le_bytes());
        h.update(&[K as u8, W as u8, STRIDE as u8, MAX_HITS as u8]);
        Some(dir.join(format!("refidx-{:016x}.bin", h.digest())))
    }

    /// 构建或命中缓存。未命中：构建后原子写缓存（tmp+rename）；
    /// 命中但校验失败（截断/损坏/参数或参考不符）：自动重建并覆盖。
    /// 返回 (索引, 是否来自缓存)。
    pub fn build_cached(reference: &Reference) -> GzResult<(RefIndex, bool)> {
        if let Some(p) = Self::cache_path(reference) {
            if p.exists() {
                match Self::load(&p, reference) {
                    Ok(idx) => return Ok((idx, true)),
                    Err(e) => eprintln!("grz: 索引缓存校验失败（{e}），重建"),
                }
            }
        }
        let idx = RefIndex::build(reference)?;
        if let Some(p) = Self::cache_path(reference) {
            if let Err(e) = idx.save(&p) {
                eprintln!("grz: 索引缓存写入失败（{e}），本次不使用缓存");
            }
        }
        Ok((idx, false))
    }

    /// 写盘（原子：同目录 tmp + rename）。布局：
    /// 头部 48B（magic‖digest‖version‖K/W/STRIDE/MAX_HITS‖n_entries‖n_contigs‖names_len）
    /// ‖ contig 名（\0 分隔）‖ 补齐到 8 对齐 ‖ entries 原始字节（repr(C) 16B/条）。
    pub fn save(&self, path: &Path) -> GzResult<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir)?;
        }
        let tmp = path.with_extension(format!("bin.tmp{}", std::process::id()));
        let mut names = Vec::new();
        for n in &self.contig_names {
            names.extend_from_slice(n.as_bytes());
            names.push(0);
        }
        let pad = (8 - names.len() % 8) % 8;
        let mut hdr = [0u8; 48];
        hdr[0..8].copy_from_slice(&CACHE_MAGIC);
        hdr[8..16].copy_from_slice(&self.ref_digest.to_le_bytes());
        hdr[16..20].copy_from_slice(&CACHE_VERSION.to_le_bytes());
        hdr[20] = K as u8;
        hdr[21] = W as u8;
        hdr[22] = STRIDE as u8;
        hdr[23] = MAX_HITS as u8;
        hdr[24..32].copy_from_slice(&(self.entries.len() as u64).to_le_bytes());
        hdr[32..40].copy_from_slice(&(self.contig_names.len() as u64).to_le_bytes());
        hdr[40..48].copy_from_slice(&(names.len() as u64).to_le_bytes());
        let mut f = File::create(&tmp)?;
        f.write_all(&hdr)?;
        f.write_all(&names)?;
        if pad > 0 {
            f.write_all(&[0u8; 8][..pad])?;
        }
        // entries：repr(C) POD 全初始化字段，raw 字节转写 sound（本地缓存同架构读写）
        let bytes: &[u8] = unsafe {
            std::slice::from_raw_parts(
                self.entries.as_ptr() as *const u8,
                self.entries.len() * std::mem::size_of::<Entry>(),
            )
        };
        f.write_all(bytes)?;
        std::fs::rename(&tmp, path)?;
        Ok(())
    }

    /// 从磁盘加载并全量校验（magic/version/参数/参考摘要/contig 名/长度一致性）。
    /// 任何不符 → Err（调用方回退重建）。
    pub fn load(path: &Path, reference: &Reference) -> GzResult<RefIndex> {
        let bad = |m: &str| GzError::InvalidFile(format!("索引缓存 {path:?}: {m}"));
        let mut f = File::open(path).map_err(|e| GzError::Io(std::io::Error::new(e.kind(), format!("索引缓存打开失败: {e}"))))?;
        let mut hdr = [0u8; 48];
        f.read_exact(&mut hdr).map_err(|_| bad("文件截断（头部不完整）"))?;
        if hdr[0..8] != CACHE_MAGIC {
            return Err(bad("magic 不符（非 grz 索引缓存）"));
        }
        let digest = u64::from_le_bytes(hdr[8..16].try_into().unwrap());
        if digest != reference.digest() {
            return Err(bad("参考摘要不符（缓存属于另一参考）"));
        }
        if u32::from_le_bytes(hdr[16..20].try_into().unwrap()) != CACHE_VERSION {
            return Err(bad("缓存版本不符"));
        }
        if hdr[20] != K as u8 || hdr[21] != W as u8 || hdr[22] != STRIDE as u8 || hdr[23] != MAX_HITS as u8 {
            return Err(bad("索引参数不符（K/W/STRIDE/MAX_HITS 已变更）"));
        }
        let n_entries = u64::from_le_bytes(hdr[24..32].try_into().unwrap());
        let n_contigs = u64::from_le_bytes(hdr[32..40].try_into().unwrap());
        let names_len = u64::from_le_bytes(hdr[40..48].try_into().unwrap());
        if n_contigs != reference.contigs.len() as u64 {
            return Err(bad("contig 数不符"));
        }
        // 防损坏文件触发巨量分配：entries 上限 2^36 条（≈1TB 索引，远超真实规模）
        if n_entries > (1u64 << 36) || names_len > 16 * 1024 * 1024 {
            return Err(bad("长度字段异常（疑似损坏）"));
        }
        let mut names = vec![0u8; names_len as usize];
        f.read_exact(&mut names).map_err(|_| bad("names 截断"))?;
        let pad = (8 - (names_len as usize % 8)) % 8;
        if pad > 0 {
            let mut pbuf = [0u8; 8];
            f.read_exact(&mut pbuf[..pad]).map_err(|_| bad("padding 截断"))?;
        }
        // contig 名还原并双保险校验（digest 已匹配，此处防解析错位）
        let mut contig_names: Vec<String> = names
            .split(|&b| b == 0)
            .map(|s| String::from_utf8_lossy(s).into_owned())
            .collect();
        if contig_names.last().map(|s| s.is_empty()).unwrap_or(false) {
            contig_names.pop(); // 末名带 \0 分隔产生的空尾
        }
        if contig_names.len() != n_contigs as usize
            || contig_names.iter().zip(reference.contigs.iter()).any(|(a, (b, _))| a != b)
        {
            return Err(bad("contig 名不符"));
        }
        // entries：alloc_zeroed（mmap 零页，实例化零成本）+ read_exact 覆写。
        // 整数 POD 全位模式合法；Vec 持有该分配，drop 时全局 allocator 释放，sound。
        let n = n_entries as usize;
        let layout = std::alloc::Layout::array::<Entry>(n).map_err(|_| bad("entries 布局异常"))?;
        let ptr = unsafe { std::alloc::alloc_zeroed(layout) } as *mut Entry;
        if ptr.is_null() {
            return Err(GzError::Io(std::io::Error::new(
                std::io::ErrorKind::OutOfMemory,
                format!("索引缓存分配失败: {n} 条"),
            )));
        }
        let mut entries = unsafe { Vec::from_raw_parts(ptr, n, n) };
        unsafe {
            let bytes = std::slice::from_raw_parts_mut(
                entries.as_mut_ptr() as *mut u8,
                n * std::mem::size_of::<Entry>(),
            );
            f.read_exact(bytes).map_err(|_| bad("entries 截断/损坏"))?;
        }
        Ok(RefIndex { entries, contig_names, ref_digest: digest })
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// 查 key 的全部命中（run 区间，命中数 ≤ MAX_HITS 由构建保证）。
    pub fn lookup(&self, key: u64) -> &[Entry] {
        // 二分：第一个 ≥ key 的位置
        let mut lo = 0usize;
        let mut hi = self.entries.len();
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.entries[mid].key < key {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let start = lo;
        let mut end = start;
        while end < self.entries.len() && self.entries[end].key == key {
            end += 1;
        }
        &self.entries[start..end]
    }
}

/// 一条比对结果：read 以 `rev` 取向对齐到参考 `contig` 的 `pos..pos+len`。
/// `mismatches` 为 (read 偏移, read 碱基)，按偏移升序——原始 read 取向坐标。
///
/// 解码规则（codec 层实现）：exp[i] = rev ? comp(ref[pos + n-1 - i]) : ref[pos + i]，
/// 再按 mismatches 逐位替换；n = read 长度（由 codec 的 SEQ_LEN 段给出）。
///
/// `split`：split（剪接）对齐描述 = (第二段起始的 read 偏移 l1, 内含子长度)。
/// 语义（v1 仅正链、单内含子）：read[0..l1) ↔ ref[pos..pos+l1)，
/// read[l1..n) ↔ ref[pos+intron+l1 .. pos+intron+n)；mismatches 语义不变
/// （对整条 read 逐位）。单段对齐为 None。
/// **注意**：codec 层的 split blob 编码落地前，split 结果一律回退字面存储
/// （无损性由构造保证，split 只影响比率）。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    pub contig: u32,
    pub pos: u64,
    pub rev: bool,
    pub mismatches: Vec<(u32, u8)>,
    pub split: Option<(u32, u64)>,
}

/// split 检测中的一个锚点簇：同 (contig, s, rev) 的种子分组 + 种子偏移统计。
/// `max_koff`/`min_koff` 用于收缩 split 点 l1 的可行窗口（见 [`Aligner::try_split`]）。
struct Cluster {
    contig: u32,
    s: i64,
    rev: bool,
    count: usize,
    max_koff: usize,
    min_koff: usize,
}

/// 比对器：持有索引；`align` 对单条 read 做 seed & extend。
#[derive(Debug, Clone)]
pub struct Aligner {
    pub index: RefIndex,
}

/// 种子候选：(contig, 隐含 read 起点, rev, k-mer 在 read 中的偏移)
type Cand = (u32, i64, bool, usize);

impl Aligner {
    pub fn new(index: RefIndex) -> Aligner {
        Aligner { index }
    }

    /// 双链种子枚举：返回 (minimizer key, k-mer 在 read 中的起始偏移, rev)。
    /// pub：供离线分析工具（examples/refstats）诊断未比对读的锚点情况。
    pub fn seeds(read: &[u8]) -> Vec<(u64, usize, bool)> {
        let n = read.len();
        let span = K + W - 1;
        let mut out = Vec::new();
        // 正链
        let mut p = 0usize;
        while p + span <= n {
            if let Some((key, pos)) = window_minimizer(read, p) {
                out.push((key, pos, false));
            }
            p += STRIDE;
        }
        // 反链：read 的 reverse complement，同规则取窗
        let rc: Vec<u8> = read
            .iter()
            .rev()
            .map(|&b| match base2(b) {
                Some(c) => b"ACGT"[(3 - c) as usize],
                None => b'N',
            })
            .collect();
        let mut p = 0usize;
        while p + span <= n {
            if let Some((key, pos)) = window_minimizer(&rc, p) {
                out.push((key, pos, true));
            }
            p += STRIDE;
        }
        out
    }

    /// 对单条 read 做比对。无法对齐（太短/无锚点/错配超限/越界）返回 None。
    ///
    /// `reference` 用于扩展阶段取参考碱基与 contig 长度。
    pub fn align(&self, read: &[u8], reference: &Reference) -> Option<Alignment> {
        let n = read.len();
        if n < K + STRIDE {
            return None; // 太短，种子不足以成簇
        }
        // 1) 种子 → 候选锚点
        // 语义：rev=false 簇表示 read = ref[s..s+n)；rev=true 簇表示 rc(read) = ref[s..s+n)。
        // 两种情况的隐含起点公式相同：种子 k-mer（在该链坐标下偏移 koff）匹配参考 g
        // → s = g - koff。rev 只决定扩展时的取向比较方式。
        let mut cands: Vec<Cand> = Vec::new();
        for (key, koff, rev) in Self::seeds(read) {
            for hit in self.index.lookup(key) {
                let ci = hit.contig as usize;
                if ci >= reference.contigs.len() {
                    continue;
                }
                let clen = reference.contigs[ci].1.len() as i64;
                let s = hit.pos as i64 - koff as i64;
                if s >= 0 && s + n as i64 <= clen {
                    cands.push((hit.contig, s, rev, koff));
                }
            }
        }
        if cands.is_empty() {
            return None;
        }

        // 2) 聚类：按 (contig, s, rev) 分组计种子数（取向纯净）；
        //    记录每簇种子偏移的 min/max（split 检测收缩 l1 可行窗口用）
        cands.sort_unstable();
        let mut clusters: Vec<Cluster> = Vec::new();
        let mut i = 0usize;
        while i < cands.len() {
            let (ci, s, rev, koff) = cands[i];
            let mut j = i + 1;
            while j < cands.len()
                && cands[j].0 == ci
                && cands[j].1 == s
                && cands[j].2 == rev
            {
                j += 1;
            }
            let group = &cands[i..j];
            clusters.push(Cluster {
                contig: ci,
                s,
                rev,
                count: j - i,
                max_koff: group.iter().map(|c| c.3).max().unwrap_or(koff),
                min_koff: group.iter().map(|c| c.3).min().unwrap_or(koff),
            });
            i = j;
        }
        // 最优簇 = 种子数最多，平手取 (contig, s, rev) 最小——确定性平手规则
        let mut best: Option<&Cluster> = None;
        for c in &clusters {
            let better = match best {
                None => true,
                Some(b) => {
                    c.count > b.count
                        || (c.count == b.count && (c.contig, c.s, c.rev) < (b.contig, b.s, b.rev))
                }
            };
            if better {
                best = Some(c);
            }
        }
        let b = best?;

        // 3) 单段扩展：全读长错配（v1 只支持替换；N/越界一律计错配）。
        //    成功 → 返回（此路径与 split 改动前逐位一致）。
        let (_, seq) = &reference.contigs[b.contig as usize];
        if let Some(mm) = Self::extend_single(read, seq, b.s, b.rev, mm_limit(read.len())) {
            return Some(Alignment {
                contig: b.contig,
                pos: b.s as u64,
                rev: b.rev,
                mismatches: mm,
                split: None,
            });
        }

        // 4) 单段失败 → 尝试 split（剪接读）：同 contig 正链双簇、单内含子。
        //    找不到合法 split → None（codec 层回退字面）。
        self.try_split(read, reference, &clusters, mm_limit(n))
    }

    /// 单段扩展：read 全读长 vs ref[s..s+n)（rev 取向按补码比较）。
    /// 错配超限返回 None（交给 codec 层回退字面）。
    fn extend_single(
        read: &[u8],
        seq: &[u8],
        s: i64,
        rev: bool,
        mm_limit: usize,
    ) -> Option<Vec<(u32, u8)>> {
        let n = read.len();
        let s = s as usize;
        let mut mismatches: Vec<(u32, u8)> = Vec::new();
        for i in 0..n {
            let rb = seq[if rev { s + n - 1 - i } else { s + i }];
            let same = match base2(read[i]) {
                Some(c) => {
                    if let Some(e) = base2(rb) {
                        // rev 取向：read[i] 应与参考碱基的补码一致
                        if rev {
                            c == 3 - e
                        } else {
                            c == e
                        }
                    } else {
                        false
                    }
                }
                None => false,
            };
            if !same {
                mismatches.push((i as u32, read[i]));
                if mismatches.len() > mm_limit {
                    return None; // 错配超限：交给 codec 层回退字面
                }
            }
        }
        Some(mismatches)
    }

    /// split（gap）检测：在锚点簇中找同 contig、正链、间隔 ≥ [`MIN_GAP`]
    /// 的簇对 (sA, sB)，按剪接模型扩展全读长：
    /// read[0..l1) ↔ ref[sA..)，read[l1..n) ↔ ref[sA+intron..)，intron = sB - sA。
    ///
    /// l1 可行窗口由种子偏移收缩：段 1 种子满足 koff + K ≤ l1（k-mer 完整落在
    /// 段内），段 2 种子满足 koff ≥ l1 → l1 ∈ [max_koff(A) + K, min_koff(B)]。
    /// 真实 l1 必在窗口内（两侧各有完美种子时）；窗口 ≤ [`MAX_SPLIT_WINDOW`]
    /// 时逐点枚举（保证精确切点），过宽则只取 lo/mid/hi（确定性采样）。
    /// 多候选都通过错配门槛时取错配最少者，平手取小 l1。
    fn try_split(
        &self,
        read: &[u8],
        reference: &Reference,
        clusters: &[Cluster],
        mm_limit: usize,
    ) -> Option<Alignment> {
        // 候选：仅正链簇；按 (contig 升序, 种子数降序, s 升序) 排——确定性。
        // 同 contig 内因 s 升序，配对时前者 s 恒小于后者。
        let mut cand: Vec<&Cluster> = clusters.iter().filter(|c| !c.rev).collect();
        cand.sort_unstable_by_key(|c| (c.contig, std::cmp::Reverse(c.count), c.s));

        // 每 contig 截前 MAX_SPLIT_CLUSTERS 个（限制配对组合数）
        let mut per_contig: u32 = u32::MAX;
        let mut kept = 0usize;
        let mut selected: Vec<&Cluster> = Vec::new();
        for c in cand {
            if c.contig != per_contig {
                per_contig = c.contig;
                kept = 0;
            }
            if kept < MAX_SPLIT_CLUSTERS {
                kept += 1;
                selected.push(c);
            }
        }

        // best = (mm 数, l1, contig, sA, intron, mm 列表)
        type Best = (usize, u32, u32, i64, u64, Vec<(u32, u8)>);
        let mut best: Option<Best> = None;
        let consider = |l1: usize,
                        a: &&Cluster,
                        intron: u64,
                        best: &mut Option<Best>| {
            if l1 < MIN_SEG || read.len() - l1 < MIN_SEG {
                return;
            }
            let al = match Self::extend_split(
                read,
                &reference.contigs[a.contig as usize].1,
                a.s,
                intron,
                l1,
                mm_limit,
            ) {
                Some(al) => al,
                None => return,
            };
            let better = match best {
                None => true,
                Some((bm, bl, _, _, _, _)) => al.len() < *bm || (al.len() == *bm && l1 < *bl as usize),
            };
            if better {
                *best = Some((al.len(), l1 as u32, a.contig, a.s, intron, al));
            }
        };

        for (x, a) in selected.iter().enumerate() {
            for b in &selected[x + 1..] {
                if a.contig != b.contig {
                    continue;
                }
                let intron = b.s - a.s;
                if intron < MIN_GAP as i64 {
                    continue;
                }
                // l1 可行窗口：[段1最后种子的 k-mer 末端, 段2最早种子的起点]，
                // 再向两侧各放宽 K/2 容差——跨切点的种子 k-mer 偶合命中（重叠
                // ≤K-1 个碱基的随机一致）会把 max_koff/min_koff 推过界；放宽后
                // 真实 l1 仍在窗口内，多余候选由"错配最少"规则自动淘汰。
                let tol = (K / 2) as i64;
                let lo = ((a.max_koff as i64 + K as i64) - tol).max(0) as usize;
                let hi = (b.min_koff as i64 + tol).max(0) as usize;
                if lo > hi {
                    continue; // 种子证据不自洽（窗口为空）
                }
                let intron = intron as u64;
                if hi - lo <= MAX_SPLIT_WINDOW {
                    for l1 in lo..=hi {
                        consider(l1, a, intron, &mut best);
                    }
                } else {
                    let mid = lo + (hi - lo) / 2;
                    for &l1 in &[lo, mid, hi] {
                        consider(l1, a, intron, &mut best);
                    }
                }
            }
        }

        let (_mmn, l1, contig, seg1_s, intron, mm) = best?;
        Some(Alignment {
            contig,
            pos: seg1_s as u64,
            rev: false,
            mismatches: mm,
            split: Some((l1, intron)),
        })
    }

    /// split 模型扩展：read[0..l1) ↔ ref[sA..)，read[l1..n) ↔ ref[sA+intron..)。
    /// 仅正链。错配超限返回 None。越界不可能：候选枚举时已按 s+n ≤ clen 过滤。
    fn extend_split(
        read: &[u8],
        seq: &[u8],
        seg1_s: i64,
        intron: u64,
        l1: usize,
        mm_limit: usize,
    ) -> Option<Vec<(u32, u8)>> {
        let seg1_s = seg1_s as usize;
        let intron = intron as usize;
        let mut mismatches: Vec<(u32, u8)> = Vec::new();
        for (i, &rb_read) in read.iter().enumerate() {
            let rpos = if i < l1 { seg1_s + i } else { seg1_s + intron + i };
            let same = match base2(rb_read) {
                Some(c) => base2(seq[rpos]).is_some_and(|e| c == e),
                None => false,
            };
            if !same {
                mismatches.push((i as u32, rb_read));
                if mismatches.len() > mm_limit {
                    return None;
                }
            }
        }
        Some(mismatches)
    }
}

/// 错配门槛：mm ≤ max(2, n/4)（[`MM_DENOM`]）
fn mm_limit(n: usize) -> usize {
    (n / MM_DENOM).max(2)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 确定性伪随机（xorshift）——测试数据生成，不引入依赖。
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
        fn base(&mut self) -> u8 {
            b"ACGT"[(self.next() % 4) as usize]
        }
    }

    fn synth_ref(contigs: &[(usize, &str, u64)]) -> Reference {
        let mut fasta = String::new();
        for (len, name, seed) in contigs {
            let mut rng = Rng(*seed);
            fasta.push('>');
            fasta.push_str(name);
            fasta.push('\n');
            for _ in 0..*len {
                fasta.push(rng.base() as char);
            }
            fasta.push('\n');
        }
        Reference::from_fasta(fasta.as_bytes()).unwrap()
    }

    #[test]
    fn roller_canonical_matches_brute() {
        // 滚动编码的规范值 == 暴力 revcomp 计算
        let mut rng = Rng(42);
        for _ in 0..1000 {
            let s: Vec<u8> = (0..K).map(|_| rng.base()).collect();
            let mut roll = Roller::new();
            for &b in &s {
                roll.push(base2(b).unwrap());
            }
            // 暴力：fwd 与 rc 的 2bit 编码
            let mut fwd = 0u64;
            let mut rc = 0u64;
            for &b in &s {
                fwd = (fwd << 2) | base2(b).unwrap();
            }
            for &b in s.iter().rev() {
                rc = (rc << 2) | (3 - base2(b).unwrap());
            }
            assert_eq!(roll.canonical(), fwd.min(rc));
        }
    }

    #[test]
    fn window_minimizer_deterministic_and_bounded() {
        let mut rng = Rng(7);
        let seq: Vec<u8> = (0..500).map(|_| rng.base()).collect();
        let a = window_minimizer(&seq, 10).unwrap();
        let b = window_minimizer(&seq, 10).unwrap();
        assert_eq!(a, b);
        // minimizer 必在窗口内
        assert!(a.1 >= 10 && a.1 + K < 10 + K + W);
        // 含 N 的窗口 → None
        let mut with_n = seq.clone();
        with_n[15] = b'N';
        assert!(window_minimizer(&with_n, 10).is_none());
    }

    #[test]
    fn index_build_sort_and_filter() {
        // 高重复参考：run 过滤生效
        let rep: String = "ACGATCGATCGATCGATCGATCGATCGATC"
            .chars()
            .cycle()
            .take(20_000)
            .collect();
        let r = Reference::from_fasta(format!(">rep\n{rep}\n").as_bytes()).unwrap();
        let idx = RefIndex::build(&r).unwrap();
        // 排序性
        for w in idx.entries.windows(2) {
            assert!(w[0].key <= w[1].key);
        }
        // 重复 key 的 run ≤ MAX_HITS
        let mut i = 0;
        while i < idx.entries.len() {
            let mut j = i + 1;
            while j < idx.entries.len() && idx.entries[j].key == idx.entries[i].key {
                j += 1;
            }
            assert!(j - i <= MAX_HITS);
            i = j;
        }
    }

    #[test]
    fn align_perfect_and_snp_reads() {
        let r = synth_ref(&[(20_000, "ctg1", 1234)]);
        let idx = RefIndex::build(&r).unwrap();
        let al = Aligner::new(idx);
        let seq = &r.contigs[0].1;

        // 完美对齐
        let read: Vec<u8> = seq[5000..5150].to_vec();
        let a = al.align(&read, &r).expect("完美读应比对上");
        assert_eq!(a.contig, 0);
        assert_eq!(a.pos, 5000);
        assert!(!a.rev);
        assert!(a.mismatches.is_empty());
        assert!(a.split.is_none());

        // 带 2 个 SNP
        let mut read2 = read.clone();
        read2[10] = if read2[10] == b'A' { b'C' } else { b'A' };
        read2[100] = if read2[100] == b'G' { b'T' } else { b'G' };
        let a2 = al.align(&read2, &r).expect("SNP 读应比对上");
        assert_eq!(a2.pos, 5000);
        assert_eq!(a2.mismatches.len(), 2);
        assert_eq!(a2.mismatches[0], (10, read2[10]));
        assert_eq!(a2.mismatches[1], (100, read2[100]));

        // 反向互补读
        let rc: Vec<u8> = seq[8000..8120]
            .iter()
            .rev()
            .map(|&b| b"TGCA"[base2(b).unwrap() as usize])
            .collect();
        let a3 = al.align(&rc, &r).expect("revcomp 读应比对上");
        assert!(a3.rev);
        assert_eq!(a3.pos, 8000);
        assert!(a3.mismatches.is_empty());
    }

    #[test]
    fn align_rejects_garbage_and_indel() {
        let r = synth_ref(&[(20_000, "ctg1", 99)]);
        let idx = RefIndex::build(&r).unwrap();
        let al = Aligner::new(idx);

        // 随机垃圾读（与参考无关）→ None
        let mut rng = Rng(5);
        let junk: Vec<u8> = (0..150).map(|_| rng.base()).collect();
        assert!(al.align(&junk, &r).is_none());

        // 高错配读（50% 突变 > n/4 阈值）→ None
        let seq = &r.contigs[0].1;
        let mut noisy: Vec<u8> = seq[3000..3100].to_vec();
        for (i, b) in noisy.iter_mut().enumerate() {
            if i % 2 == 0 {
                *b = if *b == b'A' { b'C' } else { b'A' };
            }
        }
        assert!(al.align(&noisy, &r).is_none());

        // 太短 → None
        assert!(al.align(&seq[0..K + STRIDE - 1], &r).is_none());
    }

    #[test]
    fn align_deterministic() {
        let r = synth_ref(&[(15_000, "a", 1), (15_000, "b", 2)]);
        let al = Aligner::new(RefIndex::build(&r).unwrap());
        let seq = &r.contigs[0].1;
        let read: Vec<u8> = seq[1000..1100].to_vec();
        let a1 = al.align(&read, &r);
        let a2 = al.align(&read, &r);
        assert_eq!(a1, a2);
    }

    /// 按 Alignment 模型重建 read（参考期望碱基 + 错配覆写），必须逐位一致——
    /// 无损性的构造性保证，split/单段通用。
    fn assert_reconstructs(read: &[u8], a: &Alignment, r: &Reference) {
        let seq = &r.contigs[a.contig as usize].1;
        let mm: std::collections::HashMap<u32, u8> = a.mismatches.iter().copied().collect();
        let (l1, intron) = a.split.unwrap_or((u32::MAX, 0));
        for (i, &rb) in read.iter().enumerate() {
            let expect = if (i as u32) < l1 {
                seq[a.pos as usize + i]
            } else {
                seq[a.pos as usize + intron as usize + i]
            };
            let final_b = *mm.get(&(i as u32)).unwrap_or(&expect);
            assert_eq!(rb, final_b, "重建失败于 read 偏移 {i}");
        }
    }

    #[test]
    fn align_split_spliced_read() {
        let r = synth_ref(&[(20_000, "ctg1", 1234)]);
        let al = Aligner::new(RefIndex::build(&r).unwrap());
        let seq = &r.contigs[0].1;
        // 合成剪接读：read = ref[5000..5070] + ref[8070..8130]（内含子 3000bp）
        let (seg1_s, l1, intron) = (5000usize, 70usize, 3000usize);
        let mut read: Vec<u8> = seq[seg1_s..seg1_s + l1].to_vec();
        read.extend_from_slice(&seq[seg1_s + l1 + intron..seg1_s + l1 + intron + 60]);

        let a = al
            .align(&read, &r)
            .expect("合成剪接读应给出 split 对齐");
        assert_eq!(a.contig, 0);
        assert!(!a.rev, "v1 仅正链 split");
        let (off, intr) = a.split.expect("split 字段应置位");
        assert_eq!(intr as usize, intron, "内含子长度应精确");
        // 切点在真实值附近（边界碱基偶然一致时窗口内有歧义，容差 ±12）
        assert!(
            (off as i64 - l1 as i64).abs() <= 12,
            "切点 {off} 偏离真实 {l1}"
        );
        // 错配极少（理想 = 0，边界歧义时 ≤ 数个）
        assert!(a.mismatches.len() <= 4, "错配 {} 个", a.mismatches.len());
        // 核心不变量：按对齐模型（含错配覆写）重建 read 逐位一致
        assert_reconstructs(&read, &a, &r);
        // 确定性
        assert_eq!(a, al.align(&read, &r).unwrap());
    }

    #[test]
    fn align_split_detects_small_gap_deletion() {
        let r = synth_ref(&[(20_000, "ctg1", 4321)]);
        let al = Aligner::new(RefIndex::build(&r).unwrap());
        let seq = &r.contigs[0].1;
        // 30bp 缺失读：read = ref[5000..5070] + ref[5100..5160]（跳过 ref[5070..5100)）
        // v1.1 起 gap 守卫放宽到 1bp——应检出为 gap 对齐且重建无损
        let mut read: Vec<u8> = seq[5000..5070].to_vec();
        read.extend_from_slice(&seq[5100..5160]);
        let a = al.align(&read, &r).expect("30bp 缺失读应检出 gap 对齐");
        let (off, intron) = a.split.expect("split 字段应置位");
        assert_eq!(intron, 30, "gap 长度应精确为 30");
        assert!((off as i64 - 70).abs() <= 12, "切点 {off} 应贴近 70");
        assert!(a.mismatches.len() <= 4);
        assert_reconstructs(&read, &a, &r);
    }

    #[test]
    fn align_split_detects_1bp_deletion() {
        let r = synth_ref(&[(20_000, "ctg1", 777)]);
        let al = Aligner::new(RefIndex::build(&r).unwrap());
        let seq = &r.contigs[0].1;
        // 1bp 缺失：read = ref[5000..5060] + ref[5061..5121]
        let mut read: Vec<u8> = seq[5000..5060].to_vec();
        read.extend_from_slice(&seq[5061..5121]);
        let a = al.align(&read, &r).expect("1bp 缺失读应检出");
        let (_off, intron) = a.split.expect("split 字段应置位");
        assert_eq!(intron, 1, "gap 长度应精确为 1");
        assert_reconstructs(&read, &a, &r);
    }

    #[test]
    fn align_split_rejects_unalignable_two_part() {
        let r = synth_ref(&[(20_000, "ctg1", 4321)]);
        let al = Aligner::new(RefIndex::build(&r).unwrap());
        let seq = &r.contigs[0].1;
        // 垃圾读（无种子命中）→ None（gap 放宽不产生幻影对齐）
        let mut rng = Rng(11);
        let mut junk: Vec<u8> = (0..60).map(|_| rng.base()).collect();
        junk.extend_from_slice(&seq[9000..9060]);
        assert!(al.align(&junk, &r).is_none(), "无锚点的两段垃圾读应拒绝");
    }

    #[test]
    fn index_cache_roundtrip_and_reject() {
        use std::io::Write as _;
        let r = synth_ref(&[(20_000, "ctg1", 1234), (12_000, "ctg2", 5678)]);
        let idx = RefIndex::build(&r).unwrap();
        assert!(!idx.entries.is_empty());

        let dir = std::env::temp_dir().join(format!("grz_cache_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("idx.bin");

        // 往返：保存 → 加载 → entries/名称/摘要一致，lookup 行为一致
        idx.save(&p).unwrap();
        let loaded = RefIndex::load(&p, &r).unwrap();
        assert_eq!(loaded.len(), idx.len());
        assert_eq!(loaded.entries, idx.entries);
        assert_eq!(loaded.ref_digest, r.digest());
        assert_eq!(loaded.contig_names, r.contigs.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>());
        for e in idx.entries.iter().step_by(7) {
            assert_eq!(loaded.lookup(e.key), idx.lookup(e.key));
        }

        // 截断 → 拒绝
        let data = std::fs::read(&p).unwrap();
        let mut trunc = File::create(dir.join("trunc.bin")).unwrap();
        trunc.write_all(&data[..data.len() / 2]).unwrap();
        drop(trunc);
        assert!(RefIndex::load(&dir.join("trunc.bin"), &r).is_err());

        // 另一参考（digest 不符）→ 拒绝
        let r2 = synth_ref(&[(20_000, "other", 999)]);
        assert!(RefIndex::load(&p, &r2).is_err());

        // 参数不符（篡改头部 K 字段）→ 拒绝
        let mut tampered = data.clone();
        tampered[20] = K as u8 + 1;
        let mut tf = File::create(dir.join("tampered.bin")).unwrap();
        tf.write_all(&tampered).unwrap();
        drop(tf);
        assert!(RefIndex::load(&dir.join("tampered.bin"), &r).is_err());

        std::fs::remove_dir_all(&dir).ok();
    }
}
