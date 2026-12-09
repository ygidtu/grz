#![allow(non_snake_case, clippy::needless_range_loop, dead_code)]
//! puff.c（zlib 官方 inflate 教程参考实现）的忠实直译——oracle 对照用。
//! 用法：cargo run --release --example puff_oracle -- <file.deflate|file.gz> [原文文件]
//! 重建明文写入 /tmp/opencode/md5test/puff_out.bin，给了原文则直接比对。

const MAXBITS: usize = 15;

/// puff 的 bit 读取：buf/count 累积（PULL_BYTE + BITS 语义），LSB-first
struct Bits<'a> {
    data: &'a [u8],
    pos: usize,
    buf: u64,
    count: u32,
}

impl<'a> Bits<'a> {
    fn new(data: &'a [u8]) -> Self {
        Bits { data, pos: 0, buf: 0, count: 0 }
    }
    fn bits(&mut self, n: u32) -> Option<u32> {
        while self.count < n {
            if self.pos >= self.data.len() {
                return None;
            }
            self.buf |= (self.data[self.pos] as u64) << self.count;
            self.pos += 1;
            self.count += 8;
        }
        let val = (self.buf & ((1u64 << n) - 1)) as u32;
        self.buf >>= n;
        self.count -= n;
        Some(val)
    }
    fn align_drop(&mut self) {
        // puff 的 stored 块处理：丢弃 buf 中残留位，回到字节边界
        self.pos = self.pos.saturating_sub((self.count / 8) as usize);
        // 更准确：已消耗字节 = pos - count/8（buf 中未满字节不算）；对齐 = 丢 <8 位
        self.buf = 0;
        self.count = 0;
        // pos 回退到"完整字节"边界：buf 里可能有半字节——puff 直接 NEXT_BYTE 推进，
        // 此处近似：pos 已含 buf 中字节，丢弃残留位后下一字节从 pos 继续（若 buf 空）
    }
}

struct Code {
    counts: [u16; MAXBITS + 1],
    syms: Vec<u16>,
}

impl Code {
    fn decode(&self, br: &mut Bits) -> Option<u16> {
        let mut code = 0i32;
        let mut first = 0i32;
        let mut index = 0i32;
        for len in 1..=MAXBITS as i32 {
            code |= br.bits(1)? as i32;
            let count = self.counts[len as usize] as i32;
            if code - first < count {
                return Some(self.syms[(index + code - first) as usize]);
            }
            index += count;
            first = (first + count) << 1;
            code <<= 1;
        }
        None
    }
}

/// puff 的 construct：counts → 符号表（按码长升序、同长符号升序）+ over-subscribed 检查
fn build_code(lens: &[u8]) -> Option<Code> {
    let mut counts = [0u16; MAXBITS + 1];
    for &l in lens {
        counts[l as usize] += 1;
    }
    counts[0] = 0;
    let mut left: i32 = 1;
    for len in 1..=MAXBITS {
        left <<= 1;
        left -= counts[len] as i32;
        if left < 0 {
            return None; // over-subscribed
        }
    }
    let mut syms: Vec<u16> = (0..lens.len()).filter(|&s| lens[s] > 0).map(|s| s as u16).collect();
    syms.sort_by_key(|&s| lens[s as usize]);
    Some(Code { counts, syms })
}

struct LenTab {
    bits: u8,
    value: u16,
}

fn make_tabs(bases: &[u16], extra: &[u8]) -> Vec<LenTab> {
    bases.iter().zip(extra).map(|(&v, &b)| LenTab { bits: b, value: v }).collect()
}

fn main() {
    let lENS = make_tabs(
        &[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],
        &[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],
    );
    let dISTS = make_tabs(
        &[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],
        &[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13],
    );

    let path = std::env::args().nth(1).expect("用法: puff_oracle <deflate|gz> [原文]");
    let raw = std::fs::read(&path).unwrap();
    let stream: &[u8] = if raw.len() > 18 && raw[0] == 0x1f && raw[1] == 0x8b {
        let flg = raw[3];
        let mut hlen = 10usize;
        if flg & 4 != 0 {
            let x = u16::from_le_bytes([raw[hlen + 1], raw[hlen]]) as usize;
            hlen += 2 + x;
        }
        if flg & 8 != 0 {
            while raw[hlen] != 0 { hlen += 1 }
            hlen += 1;
        }
        if flg & 16 != 0 {
            while raw[hlen] != 0 { hlen += 1 }
            hlen += 1;
        }
        if flg & 2 != 0 { hlen += 2 }
        &raw[hlen..raw.len() - 8]
    } else {
        &raw
    };

    let mut br = Bits::new(stream);
    let mut out: Vec<u8> = Vec::new();
    let mut last = false;
    while !last {
        let bfinal = br.bits(1).expect("BFINAL 读取失败");
        let btype = br.bits(2).expect("BTYPE 读取失败");
        last = bfinal != 0;
        match btype {
            0 => {
                br.align_drop();
                let len = u16::from_le_bytes([stream[br.pos], stream[br.pos + 1]]) as usize;
                br.pos += 4;
                out.extend_from_slice(&stream[br.pos..br.pos + len]);
                br.pos += len;
            }
            1 | 2 => {
                let (llens, dlens) = if btype == 1 {
                    let mut ll = vec![0u8; 288];
                    for (i, l) in ll.iter_mut().enumerate() {
                        *l = if i < 144 { 8 } else if i < 256 { 9 } else if i < 280 { 7 } else { 8 };
                    }
                    (ll, vec![5u8; 30])
                } else {
                    let hlit = br.bits(5).unwrap() as usize + 257;
                    let hdist = br.bits(5).unwrap() as usize + 1;
                    let hclen = br.bits(4).unwrap() as usize + 4;
                    let mut clens = [0u8; 19];
                    const ORDER: [usize; 19] = [16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
                    for i in 0..hclen {
                        clens[ORDER[i]] = br.bits(3).unwrap() as u8;
                    }
                    let ctable = build_code(&clens).expect("cl 表构建失败");
                    let total = hlit + hdist;
                    let mut lens = vec![0u8; total];
                    let mut i = 0;
                    while i < total {
                        let sym = ctable.decode(&mut br).expect("cl sym 解码失败");
                        if sym < 16 {
                            lens[i] = sym as u8;
                            i += 1;
                        } else {
                            let (base, eb) = match sym {
                                16 => (3u32, 2u32),
                                17 => (3u32, 3u32),
                                _ => (11u32, 7u32),
                            };
                            let rep = base + br.bits(eb).unwrap();
                            let fill = if sym == 16 { lens[i - 1] } else { 0 };
                            for k in 0..rep as usize {
                                if i + k < total {
                                    lens[i + k] = fill;
                                }
                            }
                            i += rep as usize;
                        }
                    }
                    (lens[..hlit].to_vec(), lens[hlit..].to_vec())
                };
                let ltable = build_code(&llens).expect("lit 表构建失败");
                let dtable = build_code(&dlens).expect("dist 表构建失败");
                loop {
                    let sym = ltable.decode(&mut br).expect("lit sym 解码失败");
                    if sym < 256 {
                        out.push(sym as u8);
                    } else if sym == 256 {
                        break;
                    } else {
                        let li = (sym - 257) as usize;
                        let len = lENS[li].value as usize + br.bits(lENS[li].bits as u32).unwrap() as usize;
                        let dsym = dtable.decode(&mut br).expect("dist sym 解码失败") as usize;
                        let dist = dISTS[dsym].value as usize + br.bits(dISTS[dsym].bits as u32).unwrap() as usize;
                        let start = out.len() - dist;
                        for k in 0..len {
                            let b = out[start + k];
                            out.push(b);
                        }
                    }
                }
            }
            _ => panic!("保留 BTYPE"),
        }
    }
    println!("重建 {} B", out.len());
    std::fs::write("/tmp/opencode/md5test/puff_out.bin", &out).unwrap();
    if let Some(orig_path) = std::env::args().nth(2) {
        let orig = std::fs::read(orig_path).unwrap();
        println!(
            "比对原文 {} B → {}",
            orig.len(),
            if out == orig { "一致 ✓" } else { "不一致 ✗" }
        );
    }
}