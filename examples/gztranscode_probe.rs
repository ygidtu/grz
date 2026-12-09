//! G2 立项 PoC：deflate 转码可行性探测。
//!
//! 验证三件事：
//! 1. **解析→重建回路**：真实 .gz 文件逐字节还原（multi-member、stored/fixed/dynamic 块）；
//! 2. **中间表示体积**：token 流 + Huffman 表的原始序列化大小；
//! 3. **压缩空间**：中间表示过 Brotli/LZMA 后大小（vs genozip 1.67MB / 通用天花板 3.44MB）。
//!
//! 用法：cargo run --release --example gztranscode_probe -- <file.gz>

#![allow(dead_code, unused_imports, unused_variables, unused_mut, clippy::unnecessary_cast, clippy::needless_range_loop)]
use std::io::Read;

// ---------------- 位读取器（deflate：LSB-first） ----------------

struct BitReader<'a> {
    data: &'a [u8],
    pos: usize,
    bit: u32,
}

impl<'a> BitReader<'a> {
    fn new(data: &'a [u8]) -> Self {
        BitReader { data, pos: 0, bit: 0 }
    }
    fn read_bits(&mut self, n: u32) -> Option<u32> {
        let mut v = 0u32;
        for i in 0..n {
            if self.pos >= self.data.len() {
                return None;
            }
            let b = (self.data[self.pos] >> self.bit) & 1;
            v |= (b as u32) << i;
            self.bit += 1;
            if self.bit == 8 {
                self.bit = 0;
                self.pos += 1;
            }
        }
        Some(v)
    }
    fn align_byte(&mut self) {
        if self.bit != 0 {
            self.bit = 0;
            self.pos += 1;
        }
    }
    fn bit_pos(&self) -> usize {
        self.pos * 8 + self.bit as usize
    }
}

// ---------------- 位写入器（LSB-first） ----------------

struct BitWriter {
    out: Vec<u8>,
    cur: u8,
    nbits: u32,
}

impl BitWriter {
    fn new() -> Self {
        BitWriter { out: Vec::new(), cur: 0, nbits: 0 }
    }
    fn write_bits(&mut self, val: u32, n: u32) {
        for i in 0..n {
            self.cur |= (((val >> i) & 1) << self.nbits) as u8;
            self.nbits += 1;
            if self.nbits == 8 {
                self.out.push(self.cur);
                self.cur = 0;
                self.nbits = 0;
            }
        }
    }
    /// Huffman 码：MSB-first（RFC1951：码字最高位先入流）
    fn write_code(&mut self, code: u32, len: u32) {
        for i in (0..len).rev() {
            self.cur |= (((code >> i) & 1) << self.nbits) as u8;
            self.nbits += 1;
            if self.nbits == 8 {
                self.out.push(self.cur);
                self.cur = 0;
                self.nbits = 0;
            }
        }
    }
    fn align_byte(&mut self) {
        if self.nbits != 0 {
            self.out.push(self.cur);
            self.cur = 0;
            self.nbits = 0;
        }
    }
    fn finish(mut self) -> Vec<u8> {
        self.align_byte();
        self.out
    }
}

// ---------------- 规范 Huffman 表 ----------------

struct HuffTable {
    lens: Vec<u8>,
    codes: Vec<u32>, // symbol → 码字（码长 0 = 未用）
    /// 符号按 (码长, 符号值) 升序排列——增量解码算法的查找表：
    /// 解出的 `index + (code - first)` 是**此数组的下标**，不是符号值
    sorted_syms: Vec<u16>,
    max_bits: u32,
}

impl HuffTable {
    fn new(lens: Vec<u8>) -> Option<Self> {
        let mut counts = [0u32; 16];
        for &l in &lens {
            counts[l as usize] += 1;
        }
        counts[0] = 0;
        // Kraft 校验：sum(count[l] * 2^(32-l)) <= 2^32（**不完整表合法**——
        // RFC1951 §3.2.7 允许 incomplete codes，zlib 常生成；over-subscribed 非法）
        let kraft: u64 = (1..=15).map(|l| (counts[l] as u64) << (32 - l)).sum();
        if kraft > (1u64 << 32) {
            return None;
        }
        // 规范码字分配（RFC1951 §3.2.2）
        let mut next_code = [0u32; 16];
        let mut code = 0u32;
        for l in 1..=15usize {
            code = (code + counts[l - 1]) << 1;
            next_code[l] = code as u32;
        }
        let mut codes = vec![0u32; lens.len()];
        for (sym, &l) in lens.iter().enumerate() {
            if l > 0 {
                codes[sym] = next_code[l as usize];
                next_code[l as usize] += 1;
            }
        }
        let max_bits = (1..=15).rev().find(|&l| counts[l as usize] > 0).unwrap_or(0);
        // 规范解码查找表：符号按码长升序（同长保持符号升序——stable sort）
        let mut sorted_syms: Vec<u16> = (0..lens.len())
            .filter(|&s| lens[s] > 0)
            .map(|s| s as u16)
            .collect();
        sorted_syms.sort_by_key(|&s| lens[s as usize]);
        Some(HuffTable { lens, codes, sorted_syms, max_bits })
    }

    fn decode(&self, br: &mut BitReader) -> Option<u16> {
        // zlib puff.c 标准增量解码：位只在循环末移位一次（顶部再移会双移位——
        // 本 PoC 首版即栽在此处）
        let mut code = 0i32;
        let mut first = 0i32;
        let mut index = 0i32;
        for l in 1..=self.max_bits as i32 {
            code |= br.read_bits(1)? as i32;
            let count = self.lens.iter().filter(|&&x| x as i32 == l).count() as i32;
            if code - first < count {
                let idx = (index + code - first) as usize;
                return Some(self.sorted_syms[idx]);
            }
            index += count;
            first = (first + count) << 1;
            code <<= 1;
        }
        None
    }
}

// ---------------- token 流 ----------------

#[derive(Debug, Clone)]
enum Token {
    Lit(u8),
    /// (长度符号, 长度 extra 值, 距离符号, 距离 extra 值)
    Match(u16, u32, u16, u32),
    End,
}

const LENGTH_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
    131, 163, 195, 227, 258,
];
const LENGTH_EXTRA: [u32; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const DIST_EXTRA: [u32; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12,
    13, 13,
];

/// code-length RLE 符号（保留原始编码选择，重建时逐符号重放）
#[derive(Debug, Clone, Copy)]
struct ClRle {
    sym: u8, // 0..=15 直接码长；16/17/18 带重复计数
    rep: u32,
}

struct Block {
    bfinal: bool,
    kind: u8, // 0=stored 1=fixed 2=dynamic
    stored: Option<Vec<u8>>,
    lit_lens: Option<Vec<u8>>,
    dist_lens: Option<Vec<u8>>,
    cl_lens: Option<Vec<u8>>,   // 19 项码长码码长（原始；未传输项隐式 0）
    /// 原始传输的码长码条目数（HCLEN 字段 + 4，4..=19）——重建必须只写这些，
    /// 多写/少写都会位移后续位（首版重建即栽在此处）
    hc_orig: usize,
    cl_rle: Option<Vec<ClRle>>, // 原始 RLE 序列
    tokens: Vec<Token>,
}

fn parse_block(br: &mut BitReader) -> Option<Block> {
    let bfinal = br.read_bits(1)? != 0;
    let btype = br.read_bits(2)?;
    match btype {
        0 => {
            br.align_byte();
            let len = u16::from_le_bytes([*br.data.get(br.pos)?, *br.data.get(br.pos + 1)?]) as usize;
            let nlen = u16::from_le_bytes([*br.data.get(br.pos + 2)?, *br.data.get(br.pos + 3)?]);
            if len as u16 != !nlen {
                return None;
            }
            br.pos += 4;
            let stored = br.data.get(br.pos..br.pos + len)?.to_vec();
            br.pos += len;
            Some(Block {
                bfinal, kind: 0, stored: Some(stored),
                lit_lens: None, dist_lens: None, cl_lens: None, hc_orig: 0,
                cl_rle: None, tokens: vec![],
            })
        }
        1 | 2 => {
            let (lit_lens, dist_lens, cl_lens, cl_rle, hc_orig) = if btype == 1 {
                let mut ll = vec![0u8; 288];
                for (i, l) in ll.iter_mut().enumerate() {
                    *l = if i < 144 { 8 } else if i < 256 { 9 } else if i < 280 { 7 } else { 8 };
                }
                let dl = vec![5u8; 30];
                (ll, dl, None, None, 0)
            } else {
                let hlit = br.read_bits(5)? as usize + 257;
                let hdist = br.read_bits(5)? as usize + 1;
                let hclen_field = br.read_bits(4)? as usize; // 原始字段值（重建原样写回）
                let hclen = hclen_field + 4;
                const CL_ORDER: [usize; 19] = [
                    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
                ];
                let mut cl = vec![0u8; 19];
                for i in 0..hclen {
                    cl[CL_ORDER[i]] = br.read_bits(3)? as u8;
                }
                eprintln!("  [dbg] hlit={hlit} hdist={hdist} hclen={hclen} cl={cl:?}");
                let cl_tab = match HuffTable::new(cl.clone()) {
                    Some(t) => t,
                    None => {
                        eprintln!("  [dbg] cl 表构建失败（Kraft/参数）");
                        return None;
                    }
                };
                eprintln!("  [dbg] cl 表 OK max_bits={} lens={:?}", cl_tab.max_bits, cl_tab.lens);
                let mut lens = Vec::with_capacity(hlit + hdist);
                let mut rle = Vec::new();
                let mut trace = std::env::var_os("GRZ_PROBE_TRACE").is_some();
                while lens.len() < hlit + hdist {
                    let sym = cl_tab.decode(br)?;
                    if trace { eprintln!("  [tr] RLE sym={sym} bitpos={} lens={}/{}", br.bit_pos(), lens.len(), hlit + hdist); }
                    match sym {
                        0..=15 => {
                            lens.push(sym as u8);
                            rle.push(ClRle { sym: sym as u8, rep: 1 });
                        }
                        16 => {
                            if lens.is_empty() {
                                return None;
                            }
                            let prev = *lens.last().unwrap();
                            let n = 3 + br.read_bits(2)? as usize;
                            for _ in 0..n {
                                lens.push(prev);
                            }
                            rle.push(ClRle { sym: 16, rep: n as u32 });
                        }
                        17 => {
                            let n = 3 + br.read_bits(3)? as usize;
                            lens.extend(std::iter::repeat(0u8).take(n));
                            rle.push(ClRle { sym: 17, rep: n as u32 });
                        }
                        18 => {
                            let n = 11 + br.read_bits(7)? as usize;
                            lens.extend(std::iter::repeat(0u8).take(n));
                            rle.push(ClRle { sym: 18, rep: n as u32 });
                        }
                        _ => return None,
                    }
                }
                eprintln!("  [dbg] RLE 完成: lens={} (need {}) bitpos={}", lens.len(), hlit + hdist, br.bit_pos());
                if lens.len() < hlit + hdist {
                    eprintln!("  [dbg] lens 不足");
                    return None;
                }
                lens.truncate(hlit + hdist);
                (lens[..hlit].to_vec(), lens[hlit..].to_vec(), Some(cl), Some(rle), hclen_field)
            };
            eprintln!("  [dbg] 字面表 lens 分布: {:?}", { let mut c=[0u32;16]; for &l in lit_lens.iter() { c[l as usize]+=1; } c.iter().enumerate().filter(|(_,n)| **n>0).map(|(l,n)| (l,*n)).collect::<Vec<_>>() });
            eprintln!("  [dbg] 距离表 lens: {dist_lens:?}");
            let lt = match HuffTable::new(lit_lens.clone()) { Some(t) => t, None => { eprintln!("  [dbg] 字面表构建失败"); return None; } };
            let dt = match HuffTable::new(dist_lens.clone()) { Some(t) => t, None => { eprintln!("  [dbg] 距离表构建失败"); return None; } };
            let mut tokens = Vec::new();
            let mut ttrace = std::env::var_os("GRZ_PROBE_TRACE").is_some();
            loop {
                let sym = lt.decode(br)?;
                if ttrace && tokens.len() < 10 { eprintln!("  [tr] token sym={sym} bitpos={}", br.bit_pos()); }
                match sym {
                    0..=255 => tokens.push(Token::Lit(sym as u8)),
                    256 => {
                        tokens.push(Token::End);
                        break;
                    }
                    257..=285 => {
                        let li = (sym - 257) as usize;
                        if li >= LENGTH_EXTRA.len() {
                            return None;
                        }
                        let le = br.read_bits(LENGTH_EXTRA[li])?;
                        let dsym = dt.decode(br)?;
                        if dsym as usize >= DIST_EXTRA.len() {
                            return None;
                        }
                        let de = br.read_bits(DIST_EXTRA[dsym as usize])?;
                        tokens.push(Token::Match(sym, le, dsym, de));
                    }
                    _ => return None,
                }
            }
            Some(Block {
                bfinal, kind: btype as u8, stored: None,
                lit_lens: Some(lit_lens), dist_lens: Some(dist_lens), cl_lens,
                hc_orig, cl_rle, tokens,
            })
        }
        _ => None,
    }
}

// ---------------- 重建 ----------------

fn rebuild_block(b: &Block, bw: &mut BitWriter) {
    bw.write_bits(b.bfinal as u32, 1);
    bw.write_bits(b.kind as u32, 2);
    match b.kind {
        0 => {
            bw.align_byte();
            let len = b.stored.as_ref().unwrap().len();
            bw.write_bits(len as u32, 16);
            bw.write_bits(!len as u32 & 0xFFFF, 16);
            bw.out.extend_from_slice(b.stored.as_ref().unwrap());
            // stored 后 cur/nbits 状态：extend 直接进 out，bit 状态不变（已对齐）
        }
        1 | 2 => {
            if b.kind == 2 {
                let hlit = b.lit_lens.as_ref().unwrap().len() as u32 - 257;
                let hdist = b.dist_lens.as_ref().unwrap().len() as u32 - 1;
                bw.write_bits(hlit, 5);
                bw.write_bits(hdist, 5);
                bw.write_bits(b.hc_orig as u32, 4); // 原始传输条目数-4，原样写回
                const CL_ORDER: [usize; 19] = [
                    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
                ];
                let cl_tab = HuffTable::new(b.cl_lens.clone().unwrap()).unwrap();
                // 按 CL_ORDER 写原始传输的条目（HCLEN 字段 + 4 项；未传输项隐式 0）
                for i in 0..(b.hc_orig + 4) {
                    bw.write_bits(b.cl_lens.as_ref().unwrap()[CL_ORDER[i]] as u32, 3);
                }
                // 重放原始 RLE 序列
                for r in b.cl_rle.as_ref().unwrap() {
                    cl_tab.encode(r.sym as u32, bw);
                    match r.sym {
                        16 => bw.write_bits(r.rep - 3, 2),
                        17 => bw.write_bits(r.rep - 3, 3),
                        18 => bw.write_bits(r.rep - 11, 7),
                        _ => {}
                    }
                }
            }
            let lt = HuffTable::new(b.lit_lens.clone().unwrap()).unwrap();
            let dt = HuffTable::new(b.dist_lens.clone().unwrap()).unwrap();
            for t in &b.tokens {
                match t {
                    Token::Lit(sym) => lt.encode(*sym as u32, bw),
                    Token::Match(sym, le, dsym, de) => {
                        lt.encode(*sym as u32, bw);
                        bw.write_bits(*le, LENGTH_EXTRA[(*sym - 257) as usize]);
                        dt.encode(*dsym as u32, bw);
                        bw.write_bits(*de, DIST_EXTRA[*dsym as usize]);
                    }
                    Token::End => lt.encode(256, bw),
                }
            }
        }
        _ => {}
    }
}

impl HuffTable {
    fn encode(&self, sym: u32, bw: &mut BitWriter) {
        bw.write_code(self.codes[sym as usize], self.lens[sym as usize] as u32);
    }
}

// ---------------- 主流程 ----------------

fn main() {
    let path = std::env::args().nth(1).expect("用法: gztranscode_probe <file.gz>");
    let raw = std::fs::read(&path).expect("读取失败");
    println!("输入: {path} ({} B)", raw.len());

    // gzip 容器解析（multi-member）
    let mut pos = 0usize;
    let mut member_i = 0;
    let mut all_members: Vec<(usize, Vec<Block>)> = Vec::new(); // (stream_start, blocks)
    let mut stream_ranges: Vec<(usize, usize)> = Vec::new();    // deflate 流字节范围

    while pos < raw.len() {
        if raw[pos] != 0x1f || pos + 2 > raw.len() || raw[pos + 1] != 0x8b {
            eprintln!("member {member_i}: gzip 魔数不符 @ {pos}");
            std::process::exit(1);
        }
        let flg = raw[pos + 3];
        let mut hlen = 10usize;
        if flg & 4 != 0 {
            let xlen = u16::from_le_bytes([raw[pos + hlen + 1], raw[pos + hlen]]) as usize;
            hlen += 2 + xlen;
        }
        if flg & 8 != 0 {
            while pos + hlen < raw.len() && raw[pos + hlen] != 0 {
                hlen += 1;
            }
            hlen += 1;
        }
        if flg & 16 != 0 {
            while pos + hlen < raw.len() && raw[pos + hlen] != 0 {
                hlen += 1;
            }
            hlen += 1;
        }
        if flg & 2 != 0 {
            hlen += 2;
        }
        let stream_start = pos + hlen;
        let mut br = BitReader::new(&raw[stream_start..]);
        let mut blocks = Vec::new();
        loop {
            match parse_block(&mut br) {
                Some(b) => {
                    let last = b.bfinal;
                    blocks.push(b);
                    if last {
                        break;
                    }
                }
                None => {
                    eprintln!("member {member_i}: 块解析失败 @ bit {}", br.bit_pos());
                    std::process::exit(1);
                }
            }
        }
        // 流结束：BFINAL 块后对齐到字节边界
        br.align_byte();
        let stream_end = stream_start + br.pos;
        stream_ranges.push((stream_start, stream_end));
        all_members.push((stream_start, blocks));
        pos = stream_end + 8; // CRC32 + ISIZE
        member_i += 1;
    }
    println!("members: {member_i}");

    // ---- 回路验证：重建 deflate 流 → 与原始字节比对 ----
    let mut total_ok = true;
    let mut iraw_total = 0usize;
    for (mi, (start, blocks)) in all_members.iter().enumerate() {
        let mut bw = BitWriter::new();
        for b in blocks {
            rebuild_block(b, &mut bw);
        }
        let rebuilt = bw.finish();
        let orig = &raw[*start..stream_ranges[mi].1];
        let ok = rebuilt == orig;
        total_ok &= ok;
        println!(
            "member {mi}: 重建 {} B vs 原始 {} B → {}",
            rebuilt.len(),
            orig.len(),
            if ok { "字节级一致 ✓" } else { "不一致 ✗" }
        );
        if !ok {
            // 找第一个差异位
            let mut first_bit = None;
            for i in 0..rebuilt.len().min(orig.len()) * 8 {
                let rb = (rebuilt[i >> 3] >> (i & 7)) & 1;
                let ob = (orig[i >> 3] >> (i & 7)) & 1;
                if rb != ob {
                    first_bit = Some(i);
                    break;
                }
            }
            println!("  首差异位: {:?}  rebuilt前16B: {:02x?}  orig前16B: {:02x?}",
                first_bit, &rebuilt[..rebuilt.len().min(16)], &orig[..orig.len().min(16)]);
            let _ = first_bit;
        }
        // 中间表示体积估算（token 序列化 + 表）
        for b in blocks {
            let table_size = b.lit_lens.as_ref().map(|l| l.len()).unwrap_or(0)
                + b.dist_lens.as_ref().map(|l| l.len()).unwrap_or(0)
                + b.cl_lens.as_ref().map(|l| l.len()).unwrap_or(0);
            iraw_total += table_size + b.tokens.len() * 3; // 保守：每 token ~3B
        }
    }

    if !total_ok {
        eprintln!("回路验证失败——G2 不可行或解析有 bug");
        std::process::exit(1);
    }

    // ---- 压缩空间探测：中间表示 → Brotli/LZMA ----
    // 简化：用原始 deflate 流本身作"中间表示"的代理（真实中间表示需序列化 token，
    // 此处先测通用压缩器对 deflate 流的天花板，作为下界参考）
    let deflate_stream: Vec<u8> = raw[stream_ranges[0].0..stream_ranges[0].1].to_vec();
    println!("\ndeflate 流: {} B", deflate_stream.len());
    println!("中间表示估算（表+token×3B）: {iraw_total} B");

    // 用库内压缩器测 Brotli/LZMA
    use genozip_rs::compress::Compressor;
    for (cname, c) in [("Brotli", Compressor::Brotli), ("Lzma", Compressor::Lzma)] {
        match c.encode(&deflate_stream, 9) {
            Ok(enc) => println!("{cname} 压缩 deflate 流: {} B ({:.2}x)", enc.len(), deflate_stream.len() as f64 / enc.len() as f64),
            Err(e) => println!("{cname} 压缩失败: {e}"),
        }
    }

    println!("\n=== PoC 结论 ===");
    println!("回路验证: {}", if total_ok { "通过 ✓" } else { "失败 ✗" });
    println!("→ 若回路通过，G2 全量实现可行（需序列化中间表示 + 专用压缩）");
    println!("→ 对照：genozip 1.67MB / 通用天花板 3.44MB / 原 .gz 4.21MB");
}