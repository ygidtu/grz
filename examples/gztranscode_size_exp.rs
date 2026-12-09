#![allow(dead_code, unused_imports, unused_variables, clippy::unnecessary_cast, clippy::manual_div_ceil)]
//! G2 立项 PoC：deflate 转码可行性探测。
//!
//! 验证三件事：
//! 1. **解析→重建回路**：真实 .gz 文件逐字节还原（multi-member、stored/fixed/dynamic 块）；
//! 2. **中间表示体积**：token 流 + Huffman 表的原始序列化大小；
//! 3. **压缩空间**：中间表示过 Brotli/LZMA 后大小（vs genozip 1.67MB / 通用天花板 3.44MB）。
//!
//! 用法：cargo run --release --example gztranscode_probe -- <file.gz>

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
                let cl_tab = match HuffTable::new(cl.clone()) {
                    Some(t) => t,
                    None => {
                        return None;
                    }
                };
                let mut lens = Vec::with_capacity(hlit + hdist);
                let mut rle = Vec::new();
                while lens.len() < hlit + hdist {
                    let sym = cl_tab.decode(br)?;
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
                if lens.len() < hlit + hdist {
                    return None;
                }
                lens.truncate(hlit + hdist);
                (lens[..hlit].to_vec(), lens[hlit..].to_vec(), Some(cl), Some(rle), hclen_field)
            };
            let lt = HuffTable::new(lit_lens.clone()).expect("字面表构建失败");
            let dt = HuffTable::new(dist_lens.clone()).expect("距离表构建失败");
            let mut tokens = Vec::new();
            loop {
                let sym = lt.decode(br)?;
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
// ---------------- G2 序列化实验 main ----------------
//
// 目的：产出硬数字——deflate 转码中间表示经列式化+通用压缩后能压到多小。
// 对照：原 .gz / 通用压缩天花板（~1.22x）/ genozip 1.67MB（2.53x）。
//
// 方案：
//   A 朴素：逐 token 变长序列化（op + 值字节）
//   B 列式：6 列各 1B/token（op/lit/len_sym/len_x/dist_sym/dist_x），占位 0
//   C 位式 op：op 2bit 打包（4 token/字节）+ 5 值列
// 表/结构：每块 varint+RLE 序列化（量小，单独压缩）。
// 每部分用 [Lzma9/Brotli11/Bzip2/Zstd19/Flate9/Stored] 择优，求和报总数。

use genozip_rs::compress::Compressor;
use genozip_rs::varint;

/// 码长数组 RLE 序列化：varint(总数) + (值,游程)×n
fn ser_rle_lens(out: &mut Vec<u8>, lens: &[u8]) {
    varint::write_varint(out, lens.len() as u64);
    let mut i = 0;
    while i < lens.len() {
        let v = lens[i];
        let mut run = 1usize;
        while i + run < lens.len() && lens[i + run] == v {
            run += 1;
        }
        varint::write_varint(out, v as u64);
        varint::write_varint(out, run as u64);
        i += run;
    }
}

/// 2bit 打包（op ∈ {0,1,2}，4 token/字节，LSB-first）
fn pack_2bit(vals: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; (vals.len() + 3) / 4];
    for (i, &v) in vals.iter().enumerate() {
        out[i / 4] |= (v & 3) << ((i % 4) * 2);
    }
    out
}

fn best_compress(data: &[u8]) -> (usize, &'static str, Vec<u8>) {
    let mut best = (data.len(), "stored", data.to_vec());
    for (name, c, lvl) in [
        ("lzma", Compressor::Lzma, 9u32),
        ("brotli", Compressor::Brotli, 11),
        ("bzip2", Compressor::Bzip2, 9),
        ("zstd", Compressor::Zstd, 19),
        ("flate", Compressor::Flate, 9),
    ] {
        if let Ok(enc) = c.encode(data, lvl) {
            if enc.len() < best.0 {
                best = (enc.len(), name, enc);
            }
        }
    }
    best
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("用法: gztranscode_size_exp <file.gz>");
    let raw = std::fs::read(&path).expect("读取失败");
    println!("输入: {path} ({} B)", raw.len());

    // ---- 1. 容器解析（与 probe 相同逻辑）----
    let mut pos = 0usize;
    let mut all_blocks: Vec<Vec<Block>> = Vec::new();
    let mut stream_total = 0usize;
    while pos < raw.len() {
        if raw[pos] != 0x1f || pos + 2 > raw.len() || raw[pos + 1] != 0x8b {
            eprintln!("gzip 魔数不符 @ {pos}");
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
                    eprintln!("块解析失败 @ bit {}", br.bit_pos());
                    std::process::exit(1);
                }
            }
        }
        br.align_byte();
        stream_total += br.pos;
        all_blocks.push(blocks);
        pos = stream_start + br.pos + 8;
    }
    println!("members: {}，deflate 流总计: {} B", all_blocks.len(), stream_total);

    // ---- 2. 结构 blob ----
    let mut struct_blob: Vec<u8> = Vec::new();
    varint::write_varint(&mut struct_blob, all_blocks.len() as u64);
    for blocks in &all_blocks {
        varint::write_varint(&mut struct_blob, blocks.len() as u64);
        for b in blocks {
            struct_blob.push(b.kind);
            struct_blob.push(b.bfinal as u8);
            match b.kind {
                0 => varint::write_varint(&mut struct_blob, b.stored.as_ref().unwrap().len() as u64),
                1 => {}
                _ => {
                    varint::write_varint(&mut struct_blob, b.lit_lens.as_ref().unwrap().len() as u64);
                    varint::write_varint(&mut struct_blob, b.dist_lens.as_ref().unwrap().len() as u64);
                    struct_blob.push(b.hc_orig as u8);
                    ser_rle_lens(&mut struct_blob, &b.cl_lens.as_ref().unwrap()[..b.hc_orig + 4]);
                    ser_rle_lens(&mut struct_blob, b.lit_lens.as_ref().unwrap());
                    ser_rle_lens(&mut struct_blob, b.dist_lens.as_ref().unwrap());
                    let rle = b.cl_rle.as_ref().unwrap();
                    varint::write_varint(&mut struct_blob, rle.len() as u64);
                    for r in rle {
                        varint::write_varint(&mut struct_blob, r.sym as u64);
                        varint::write_varint(&mut struct_blob, r.rep as u64);
                    }
                }
            }
        }
    }

    // ---- 3. token 列 ----
    let mut n_lit = 0usize;
    let mut n_match = 0usize;
    let mut n_end = 0usize;
    // 方案 A：朴素变长
    let mut plan_a: Vec<u8> = Vec::new();
    // 方案 B/C 共享列
    let mut col_op: Vec<u8> = Vec::new();
    let mut col_lit: Vec<u8> = Vec::new();
    let mut col_len_sym: Vec<u16> = Vec::new();  // 长度符号 257-285 超 u8
    let mut col_len_x: Vec<u8> = Vec::new();
    let mut col_dist_sym: Vec<u8> = Vec::new();
    let mut col_dist_x: Vec<u8> = Vec::new();

    for blocks in &all_blocks {
        for b in blocks {
            for t in &b.tokens {
                match t {
                    Token::Lit(v) => {
                        n_lit += 1;
                        plan_a.push(0);
                        plan_a.push(*v);
                        col_op.push(0);
                        col_lit.push(*v);
                        col_len_sym.push(0);
                        col_len_x.push(0);
                        col_dist_sym.push(0);
                        col_dist_x.push(0);
                    }
                    Token::Match(sym, le, dsym, de) => {
                        n_match += 1;
                        plan_a.push(1);
                        plan_a.extend_from_slice(&sym.to_le_bytes()); // u16（285 > 255）
                        plan_a.push(*le as u8);
                        plan_a.push(*dsym as u8);
                        plan_a.push(*de as u8);
                        col_op.push(1);
                        col_lit.push(0);
                        col_len_sym.push(*sym);
                        col_len_x.push(*le as u8);
                        col_dist_sym.push(*dsym as u8);
                        col_dist_x.push(*de as u8);
                    }
                    Token::End => {
                        n_end += 1;
                        plan_a.push(2);
                        col_op.push(2);
                        col_lit.push(0);
                        col_len_sym.push(0);
                        col_len_x.push(0);
                        col_dist_sym.push(0);
                        col_dist_x.push(0);
                    }
                }
            }
        }
    }
    let n_tok = n_lit + n_match + n_end;
    println!(
        "token: 共 {n_tok}（lit {n_lit} / match {n_match} / end {n_end}），匹配率 {:.1}%",
        n_match as f64 / n_tok.max(1) as f64 * 100.0
    );

    // ---- 4. 压缩与汇报 ----
    let orig_gz = raw.len();
    println!("\n=== 中间表示压缩实验 ===");
    println!("对照: 原 .gz {orig_gz} B | genozip 参考 1,667,160 B（2.53x）");

    let report = |name: &str, parts: &[(&str, Vec<u8>)]| {
        let raw_total: usize = parts.iter().map(|(_, p)| p.len()).sum();
        let mut comp_total = 0usize;
        let mut detail = Vec::new();
        for (pname, p) in parts {
            let (cs, cname, _) = best_compress(p);
            comp_total += cs;
            detail.push(format!("{pname}:{cs}({cname})"));
        }
        println!(
            "{name:<12} 原始 {raw_total:>9} B → 最优 {comp_total:>9} B  vs 原.gz {:>6.2}%",
            comp_total as f64 / orig_gz as f64 * 100.0
        );
        println!("             列明细: {}", detail.join(" "));
        comp_total
    };

    // u16 列 → 字节（LE；占位 0 的高字节压缩后趋近于无）
    let mut len_sym_bytes = Vec::with_capacity(col_len_sym.len() * 2);
    for &sv in &col_len_sym {
        len_sym_bytes.extend_from_slice(&sv.to_le_bytes());
    }
    // 方案 A
    report("A 朴素", &[("A", plan_a), ("struct", struct_blob.clone())]);
    // 方案 B：6 列（lenS 为 u16→LE 字节）
    report(
        "B 列式",
        &[
            ("op", col_op.clone()),
            ("lit", col_lit.clone()),
            ("lenS", len_sym_bytes.clone()),
            ("lenX", col_len_x.clone()),
            ("dS", col_dist_sym.clone()),
            ("dX", col_dist_x.clone()),
            ("struct", struct_blob.clone()),
        ],
    );
    // 方案 C：op 2bit + 5 值列
    report(
        "C 位op",
        &[
            ("op2", pack_2bit(&col_op)),
            ("lit", col_lit.clone()),
            ("lenS", len_sym_bytes.clone()),
            ("lenX", col_len_x.clone()),
            ("dS", col_dist_sym.clone()),
            ("dX", col_dist_x.clone()),
            ("struct", struct_blob),
        ],
    );
}