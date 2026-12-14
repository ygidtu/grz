//! SEQ 专用模型（T2.3 方向，clean-room）：碱基（nibble）流上的自适应上下文模型。
//!
//! 定位：建模是本体，熵编码阶段是商用件（算术/range coder，算法公开），
//! 待模型交叉熵实测优于现有后端后再接入——本模块先只含模型与交叉熵度量。
//!
//! 交叉熵 = 模型对数据的理想码长（每符号 -log2 p(sym|ctx) 之和），
//! 与熵编码实现无关，用于度量建模能力本身。
//!
//! v1：order-k 上下文（前 k 个 nibble）+ 自适应计数（定期减半归一）。
//! 字母表固定 16（nibble 全集），未用符号靠先验计数自然压至低概率。

/// 自适应上下文模型：context = 前 order 个符号，字母表 16。
pub struct CtxModel {
    counts: Vec<u32>, // [ctx * 16 + sym]
    totals: Vec<u32>, // [ctx]
    mask: u32,        // ctx 掩码 = (1 << (4*order)) - 1（order≤4 → ≤16 位）
}

const SYMS: usize = 16;
/// 上下文计数总和达到该值即减半归一（保持先验权重相对稳定）。
const NORM: u32 = 1 << 14;

impl CtxModel {
    pub fn new(order: usize) -> Self {
        assert!((1..=4).contains(&order), "order 应在 1..=4");
        let n_ctx = 1usize << (4 * order);
        Self {
            counts: vec![1; n_ctx * SYMS], // 先验 1：避免零概率
            totals: vec![SYMS as u32; n_ctx],
            mask: (n_ctx - 1) as u32,
        }
    }

    /// 当前上下文下的累计频率表 + 总数（cum[0]=0，符号 s 的窗口 = [cum[s], cum[s+1])）。
    pub fn cumfreqs(&self, hist: u32) -> ([u32; SYMS + 1], u32) {
        let ctx = (hist & self.mask) as usize;
        let mut cum = [0u32; SYMS + 1];
        for s in 0..SYMS {
            cum[s + 1] = cum[s] + self.counts[ctx * SYMS + s];
        }
        (cum, cum[SYMS])
    }

    /// 把 sym 并入模型（计数 + 归一 + 历史滚动）。
    pub fn update(&mut self, hist: &mut u32, sym: usize) {
        let ctx = (*hist & self.mask) as usize;
        let i = ctx * SYMS + sym;
        self.counts[i] += 1;
        self.totals[ctx] += 1;
        if self.totals[ctx] >= NORM {
            let mut t = 0u32;
            for s in 0..SYMS {
                let c = &mut self.counts[ctx * SYMS + s];
                *c = (*c).div_ceil(2);
                t += *c;
            }
            self.totals[ctx] = t;
        }
        *hist = ((*hist << 4) | sym as u32) & self.mask;
    }

    /// 返回 sym 在当前模型下的理想码长（bits），随后把 sym 并入模型。
    /// hist 为滚动历史（低 4*order 位 = 最近 order 个 nibble，新符号在低位）。
    pub fn observe(&mut self, hist: &mut u32, sym: usize) -> f64 {
        let (cum, tot) = self.cumfreqs(*hist);
        let p = (cum[sym + 1] - cum[sym]) as f64 / tot as f64;
        self.update(hist, sym);
        -p.log2()
    }
}

// ------------------------- 熵阶段：range coder（商用公有算法实现） -------------------------
//
// 定位：range coding 是公开算法的商用件，仅负责把模型概率无损落地；
// 建模主体是 CtxModel，本部分不是工作目标，更不是"编码器优化"。

const RC_TOP: u32 = 1 << 24;

pub struct RangeEncoder {
    low: u64, // 低 32 位窗口 + bit32 进位位
    range: u32,
    cache: u8,
    cache_size: u8, // 悬置的 0xFF 字节数（可能因进位变 0x00）
    out: Vec<u8>,
}

impl RangeEncoder {
    fn new() -> Self {
        Self { low: 0, range: u32::MAX, cache: 0, cache_size: 0, out: Vec::new() }
    }

    fn shift_low(&mut self) {
        let carry = (self.low >> 32) as u8;
        let top = ((self.low as u32) >> 24) as u8;
        if carry != 0 || top != 0xFF {
            self.out.push(self.cache.wrapping_add(carry));
            for _ in 0..self.cache_size {
                self.out.push(0xFFu8.wrapping_add(carry));
            }
            self.cache = top;
            self.cache_size = 0;
        } else {
            self.cache_size = self.cache_size.saturating_add(1);
        }
        // 滑出已发射的顶字节：u32 左移 8 位天然丢弃高位，无需再掩码
        self.low = ((self.low as u32) << 8) as u64;
    }

    fn encode(&mut self, cum: u32, freq: u32, tot: u32) {
        self.range /= tot;
        self.low += (cum as u64) * self.range as u64;
        self.range *= freq;
        while self.range < RC_TOP {
            self.shift_low();
            self.range <<= 8;
        }
    }

    fn finish(mut self) -> Vec<u8> {
        for _ in 0..5 {
            self.shift_low();
        }
        self.out.push(self.cache);
        for _ in 0..self.cache_size {
            self.out.push(0xFF);
        }
        self.out
    }
}

pub struct RangeDecoder<'a> {
    code: u32,
    range: u32,
    data: &'a [u8],
    pos: usize,
}

impl<'a> RangeDecoder<'a> {
    fn new(data: &'a [u8]) -> Self {
        let mut code = 0u32;
        for i in 1..5 {
            code = (code << 8) | data.get(i).copied().unwrap_or(0) as u32;
        }
        Self { code, range: u32::MAX, data, pos: 5 }
    }

    fn byte(&mut self) -> u8 {
        let b = self.data.get(self.pos).copied().unwrap_or(0);
        self.pos += 1;
        b
    }

    /// 按累计频率表解码一个符号；cum[s] ≤ code/range < cum[s+1]。
    fn decode(&mut self, cum: &[u32; 17], tot: u32) -> usize {
        self.range /= tot;
        let mut s = 0usize;
        while s + 1 < SYMS && (cum[s + 1] as u64) * self.range as u64 <= self.code as u64 {
            s += 1;
        }
        self.code -= cum[s] * self.range;
        self.range *= cum[s + 1] - cum[s];
        while self.range < RC_TOP {
            self.code = (self.code << 8) | self.byte() as u32;
            self.range <<= 8;
        }
        s
    }
}

/// SEQ 专用模型压缩：输入按字节流处理（每字节拆 2 个 nibble），order-2 上下文 + range 编码。
/// 输出 = varint(原始长度) + 编码字节流。
pub fn compress_dna(input: &[u8]) -> Vec<u8> {
    let mut model = CtxModel::new(DNA_ORDER);
    let mut enc = RangeEncoder::new();
    let mut hist = 0u32;
    for &byte in input {
        for nib in [((byte >> 4) & 0xf) as usize, (byte & 0xf) as usize] {
            let (cum, tot) = model.cumfreqs(hist);
            enc.encode(cum[nib], cum[nib + 1] - cum[nib], tot);
            model.update(&mut hist, nib);
        }
    }
    let coded = enc.finish();
    let mut out = Vec::with_capacity(coded.len() + 4);
    crate::varint::write_varint(&mut out, input.len() as u64);
    out.extend_from_slice(&coded);
    out
}

/// SEQ 专用模型解压（compress_dna 的逆）。
pub fn decompress_dna(input: &[u8]) -> Option<Vec<u8>> {
    let mut pos = 0usize;
    let n = crate::varint::read_varint(input, &mut pos).ok()? as usize;
    let mut dec = RangeDecoder::new(&input[pos..]);
    let mut model = CtxModel::new(DNA_ORDER);
    let mut hist = 0u32;
    let mut out = vec![0u8; n];
    for slot in out.iter_mut() {
        let mut byte = 0u8;
        for _ in 0..2 {
            let (cum, tot) = model.cumfreqs(hist);
            let nib = dec.decode(&cum, tot) as u8;
            byte = (byte << 4) | nib;
            model.update(&mut hist, nib as usize);
        }
        *slot = byte;
    }
    Some(out)
}

/// 集成用模型阶数（order-2：上下文收敛快、计数表小；rep.bam 交叉熵实测 order 间差异 <5%）。
pub const DNA_ORDER: usize = 2;

// ------------------------- v2：记录级去重模型 -------------------------
//
// 数据结构实测（rep.bam）：57.9% reads 为精确重复（780k 条仅 328,575 条唯一序列）。
// 冗余是长程的（重复 reads），v1 局部上下文模型天然不可见（实测差 LZMA 3.4-3.8×）。
// v2 表示：唯一序列字典（首次出现序，4bit nibble 打包，与现有 SEQ 段同口径）
//        + 每记录字典索引列。重复质量 → 显式索引；唯一内容 → 干净列。

const SEQ_TABLE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// 4bit nibble 打包（与 parse::bam::pack_seq_4bit 同口径：2 碱基/字节，高 nibble 在前，补齐字节边界）。
fn pack_nibbles(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len().div_ceil(2));
    let mut acc = 0u8;
    let mut n = 0u32;
    for &b in seq {
        let nib = SEQ_TABLE.iter().position(|&c| c == b).unwrap_or(15) as u8;
        acc = (acc << 4) | nib;
        n += 1;
        if n == 2 {
            out.push(acc);
            acc = 0;
            n = 0;
        }
    }
    if n == 1 {
        out.push(acc << 4);
    }
    out
}

/// 构建去重模型：字典（唯一序列，首次出现序）+ 每记录索引。
pub fn build_dedup(seqs: &[&[u8]]) -> (Vec<Vec<u8>>, Vec<u32>) {
    let mut dict: Vec<Vec<u8>> = Vec::new();
    let mut pos: std::collections::HashMap<Vec<u8>, u32> = std::collections::HashMap::new();
    let mut index = Vec::with_capacity(seqs.len());
    for s in seqs {
        let packed = pack_nibbles(s);
        let e = match pos.get(&packed) {
            Some(&i) => i,
            None => {
                let i = dict.len() as u32;
                pos.insert(packed.clone(), i);
                dict.push(packed);
                i
            }
        };
        index.push(e);
    }
    (dict, index)
}

/// 序列化：varint(字典条数) + [varint(字节长)+nibble 数据]* + varint(记录数) + varint(索引)*
pub fn serialize_dedup(dict: &[Vec<u8>], index: &[u32]) -> Vec<u8> {
    let mut out = Vec::new();
    crate::varint::write_varint(&mut out, dict.len() as u64);
    for e in dict {
        crate::varint::write_varint(&mut out, e.len() as u64);
        out.extend_from_slice(e);
    }
    crate::varint::write_varint(&mut out, index.len() as u64);
    for &i in index {
        crate::varint::write_varint(&mut out, i as u64);
    }
    out
}

/// 反序列化（与 serialize_dedup 互逆）。
pub fn deserialize_dedup(buf: &[u8]) -> Option<(Vec<Vec<u8>>, Vec<u32>)> {
    let mut p = 0usize;
    let rv = |p: &mut usize| -> Option<u64> {
        let mut v = 0u64;
        let mut shift = 0;
        loop {
            if *p >= buf.len() {
                return None;
            }
            let b = buf[*p];
            *p += 1;
            v |= ((b & 0x7f) as u64) << shift;
            if b & 0x80 == 0 {
                return Some(v);
            }
            shift += 7;
        }
    };
    let nd = rv(&mut p)? as usize;
    let mut dict = Vec::with_capacity(nd);
    for _ in 0..nd {
        let l = rv(&mut p)? as usize;
        if p + l > buf.len() {
            return None;
        }
        dict.push(buf[p..p + l].to_vec());
        p += l;
    }
    let n = rv(&mut p)? as usize;
    let mut index = Vec::with_capacity(n);
    for _ in 0..n {
        index.push(rv(&mut p)? as u32);
    }
    Some((dict, index))
}

/// 由模型还原每条记录的原始碱基序列（往返自检用）。
pub fn rebuild_dedup(dict: &[Vec<u8>], index: &[u32]) -> Vec<Vec<u8>> {
    index
        .iter()
        .map(|&i| {
            dict[i as usize]
                .iter()
                .flat_map(|&byte| {
                    [SEQ_TABLE[(byte >> 4) as usize], SEQ_TABLE[(byte & 0xf) as usize]]
                })
                .collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dedup_roundtrip_and_shrink() {
        // 构造：3 条唯一序列 + 大量重复
        let uniq: Vec<Vec<u8>> =
            vec![b"ACGTACGTAC".to_vec(), b"TTTTACGTAC".to_vec(), b"ACGTACGTAA".to_vec()];
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        for round in 0..10 {
            for (i, u) in uniq.iter().enumerate() {
                if (i + round) % 3 != 2 {
                    // 每轮 2/3 出现 → ~2/3 重复
                    seqs.push(u.clone());
                }
            }
        }
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let (dict, index) = build_dedup(&refs);
        assert_eq!(dict.len(), 3, "字典应只有 3 条唯一序列");
        // 往返
        let blob = serialize_dedup(&dict, &index);
        let (d2, i2) = deserialize_dedup(&blob).expect("反序列化");
        assert_eq!(d2, dict);
        assert_eq!(i2, index);
        let back = rebuild_dedup(&d2, &i2);
        // nibble 补齐会丢奇数长度尾 nibble——构造用偶数长度序列，应逐字节一致
        assert_eq!(back, seqs);
    }

    #[test]
    fn dedup_odd_length_roundtrip() {
        // 奇数长度序列：补齐字节在还原时会多出一个尾碱基——rebuild 需按原长截断。
        // 此测试固定当前行为：奇数长度记录的还原依赖外部提供的原长（见 measure example 的处理）。
        let seq = b"ACG".to_vec(); // 3 碱基（奇数）
        let refs: Vec<&[u8]> = vec![&seq];
        let (dict, index) = build_dedup(&refs);
        let back = rebuild_dedup(&dict, &index);
        assert_eq!(back[0].len(), 4, "当前实现还原为补齐后的 4 碱基（集成时需按原长截断）");
        assert_eq!(&back[0][..3], &seq[..]);
    }

    #[test]
    fn range_coder_standalone_roundtrip() {
        // 隔离编码器/解码器本身：用均匀频率（tot=16, 每符号 freq=1）往返一个符号序列。
        // 与模型无关——任何失败都是 range coder 的锅。
        let cum: [u32; 17] = std::array::from_fn(|i| i as u32); // cum[s]=s, tot=16
        let syms: Vec<usize> = (0..500).map(|i| (i * 7 + 3) % 16).collect();

        let mut enc = RangeEncoder::new();
        for &s in &syms {
            enc.encode(cum[s], 1, 16);
        }
        let coded = enc.finish();

        let mut dec = RangeDecoder::new(&coded);
        for &expect in &syms {
            let got = dec.decode(&cum, 16);
            assert_eq!(got, expect, "均匀频率往返失败于符号 {expect}");
        }
    }

    #[test]
    fn dna_codec_roundtrip_random_and_biased() {
        // range coder + 模型整体往返：随机流、偏斜流、空、各种长度
        let mut seed = 42u64;
        for len in [0usize, 1, 2, 3, 7, 100, 1000, 5000] {
            let mut data = vec![0u8; len];
            for b in data.iter_mut() {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                *b = (seed >> 33) as u8;
            }
            let c = compress_dna(&data);
            let d = decompress_dna(&c).expect("随机流解码");
            assert_eq!(d, data, "随机流 len={len}");
        }
        // 偏斜流：模型应实际压缩（nibble 分布极不均匀）
        let data: Vec<u8> = (0..20000).map(|i| if i % 4 == 0 { 0x41 } else { 0x43 }).collect();
        let c = compress_dna(&data);
        assert!(c.len() * 2 < data.len(), "偏斜流应显著压缩：{} vs {}", c.len(), data.len());
        assert_eq!(decompress_dna(&c).unwrap(), data);
        // 恒定流
        let data = vec![0x41u8; 10000];
        let c = compress_dna(&data);
        assert_eq!(decompress_dna(&c).unwrap(), data);
    }

    #[test]
    fn deterministic_repeat_converges_to_low_entropy() {
        // 恒定符号流：模型应收敛到 p→1，交叉熵→0
        let mut m = CtxModel::new(2);
        let mut hist = 0u32;
        let mut bits = 0f64;
        for _ in 0..100_000 {
            bits += m.observe(&mut hist, 4);
        }
        assert!(bits / 100_000.0 < 0.05, "重复流平均码长应趋近 0，实际 {bits}");
    }

    #[test]
    fn uniform_stream_stays_near_alphabet_entropy() {
        // 均匀随机 16 符号流：交叉熵应接近 log2(16)=4（模型不恶化）
        let mut m = CtxModel::new(2);
        let mut hist = 0u32;
        let mut bits = 0f64;
        let mut seed = 12345u64;
        for _ in 0..200_000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let sym = ((seed >> 33) as usize) & 15;
            bits += m.observe(&mut hist, sym);
        }
        let avg = bits / 200_000.0;
        assert!(avg > 3.5 && avg <= 4.05, "均匀流应接近 4 bits，实际 {avg}");
    }

    #[test]
    fn markov_source_order_matters() {
        // 一阶马尔可夫源：order-1 是正确结构；order-2 上下文更多、稀释更重
        //（10 万样本喂不满 4096 个计数器），order-1 应明显更优——
        // 同时验证 hist 滚动/上下文提取逻辑正确。
        let mut seed = 987654321u64;
        let mut syms = Vec::with_capacity(100_000);
        let mut prev = 0usize;
        for _ in 0..100_000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let r = (seed >> 33) as usize;
            // 70% 延续 prev，30% 随机
            let sym = if r % 10 < 7 { prev } else { r & 15 };
            syms.push(sym);
            prev = sym;
        }
        let mut bits0 = 0f64;
        let mut m0 = CtxModel::new(1);
        let mut h0 = 0u32;
        let mut bits1 = 0f64;
        let mut m1 = CtxModel::new(2);
        let mut h1 = 0u32;
        for &s in &syms {
            bits0 += m0.observe(&mut h0, s);
            bits1 += m1.observe(&mut h1, s);
        }
        assert!(bits0 < bits1, "一阶源上 order-1 应不劣于 order-2：{bits0} vs {bits1}");
    }
}
