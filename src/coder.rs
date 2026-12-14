//! 专用编码层（"coder"）——对应 genozip 的 DSOC/SMOC/EXOC/ACGT 等“按字段特性做的可逆变换”。
//!
//! 这一层在通用压缩器之前运行，把同类型数据变换成更利于压缩的形态：
//! - `Raw`      : 恒等变换（保底，保证一定可逆）。
//! - `Delta`    : 逐字节差分（QUAL 的 ASCII 常相邻接近 → 差分后多为小值）。
//! - `Acgt2bit` : SEQ 碱基的 2-bit 打包。纯 ACGT 走旧格式；含少量异常
//!   （N/小写等，占比 ≤5%）时走 CODEC_ACGT 等价格式：2-bit 主段（LSB-first）
//!   + 等长异常流（ACGT→0、acgt→1、其他→原字符），对应 genozip `codec_acgt.c`
//!   的 NONREF/NONREF_X 双段语义。
//!
//! 注意：这些都是**自研的简化实现**，只借鉴“先做字段级可逆变换、再通用压缩”的思想，
//! 不与 genozip 的真实编码字节兼容。
use crate::error::{GzError, GzResult};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Codec {
    Raw,
    Delta,
    Acgt2bit,
    Fqz,
    Monochar,
}

impl Codec {
    pub fn id(&self) -> u8 {
        match self {
            Codec::Raw => 0,
            Codec::Delta => 1,
            Codec::Acgt2bit => 2,
            Codec::Fqz => 3,
            Codec::Monochar => 4,
        }
    }

    pub fn from_id(id: u8) -> GzResult<Codec> {
        match id {
            0 => Ok(Codec::Raw),
            1 => Ok(Codec::Delta),
            2 => Ok(Codec::Acgt2bit),
            3 => Ok(Codec::Fqz),
            4 => Ok(Codec::Monochar),
            _ => Err(GzError::InvalidFile(format!("未知 codec id={id}"))),
        }
    }

    /// 全部字节相同？（Monochar 判据，含空段不算）
    #[inline]
    fn is_monochar(data: &[u8]) -> bool {
        !data.is_empty() && data.windows(2).all(|w| w[0] == w[1])
    }

    /// Acgt2bit 判据（CODEC_ACGT 的域约束复刻）：
    /// 1. 域门——异常字节只允许 DNA 字母表（genozip `_acgt_encode` 表域：
    ///    IUPAC 简并码 N/R/Y/S/W/K/M/B/D/H/V/U 及小写）。二进制字节一律不合格：
    ///    异常流的标记值 0/1 会与原始字节 0x00/0x01 冲突（genozip 靠调用方
    ///    “仅 DNA 字符”的前置验证规避，grz 在判据里显式兜底）。
    /// 2. 占比门——异常 ≤5%（mouse 实测 30M 碱基仅 139 个 N，异常流开销可忽略；
    ///    异常过多时打包收益消失，回退 Raw 让压缩器直接处理）。
    #[inline]
    fn acgt_worth_packing(data: &[u8]) -> bool {
        if data.is_empty() {
            return false;
        }
        let mut exc = 0usize;
        for &b in data {
            if matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') {
                continue;
            }
            if !matches!(
                b,
                b'N' | b'n' | b'R' | b'r' | b'Y' | b'y' | b'S' | b's' | b'W' | b'w' | b'K'
                | b'k' | b'M' | b'm' | b'B' | b'b' | b'D' | b'd' | b'H' | b'h' | b'V' | b'v'
                | b'U' | b'u'
            ) {
                return false;
            }
            exc += 1;
            if exc * 20 > data.len() {
                return false;
            }
        }
        true
    }

    /// 根据数据内容自动挑选最合适的编码（类似 genozip 的 assign_best_codec）。
    pub fn pick(data: &[u8]) -> Codec {
        // 全同字节（如整段同一碱基/同一质量档）→ 2 字节表示，优于任何字母表打包。
        if Self::is_monochar(data) {
            return Codec::Monochar;
        }
        if Self::acgt_worth_packing(data) {
            return Codec::Acgt2bit;
        }
        // 质量类数据（可打印 ASCII、取值集中在少数几档）→ fqz 码本通常优于差分。
        if fqz_looks_helpful(data) {
            return Codec::Fqz;
        }
        // 对 QUAL 这类“相邻字节接近”的数据，差分通常更省；用启发式判断是否值得。
        if delta_looks_helpful(data) {
            return Codec::Delta;
        }
        Codec::Raw
    }

    pub fn encode(&self, data: &[u8]) -> GzResult<Vec<u8>> {
        match self {
            Codec::Raw => Ok(data.to_vec()),
            Codec::Delta => {
                let mut out = Vec::with_capacity(data.len());
                let mut prev = 0u8;
                for &b in data {
                    out.push(b.wrapping_sub(prev));
                    prev = b;
                }
                Ok(out)
            }
            Codec::Acgt2bit => {
                // 首字节为标志：1=旧格式纯 ACGT 打包（MSB-first）；
                // 2=CODEC_ACGT 等价格式（LSB-first 主段 + 等长异常流）；
                // 0=回退原始（防御性，保证可逆）。
                if data.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
                    let mut out = Vec::with_capacity(1 + data.len().div_ceil(4));
                    out.push(1);
                    let mut acc = 0u8;
                    let mut nbits = 0u32;
                    for &b in data {
                        let v: u8 = match b {
                            b'A' => 0,
                            b'C' => 1,
                            b'G' => 2,
                            _ => 3, // T
                        };
                        acc = (acc << 2) | v;
                        nbits += 2;
                        if nbits == 8 {
                            out.push(acc);
                            acc = 0;
                            nbits = 0;
                        }
                    }
                    if nbits > 0 {
                        // 末尾不足 8 位，左对齐补齐，解码时按 recon_len 截断。
                        out.push(acc << (8 - nbits));
                    }
                    Ok(out)
                } else if Self::acgt_worth_packing(data) {
                    // CODEC_ACGT 等价（codec_acgt.c codec_acgt_compress）：
                    // 主段——碱基 2-bit 打包，A/a→0、C/c→1、G/g→2、T/t→3、其他→0
                    // （非 ACGT 的打包值无意义，解码时由异常流覆盖）；
                    // 位序 LSB-first（genozip LTEN：保持碱基顺序，比率约 +2%）。
                    // 异常流——与原数据等长逐位对应：ACGT→0、acgt→1（小写标记）、
                    // 其他字符原样存放（N、IUPAC 等），随主段一起进压缩器。
                    let mut out = Vec::with_capacity(1 + data.len() / 4 + data.len());
                    out.push(2);
                    let mut acc = 0u8;
                    let mut nbits = 0u32;
                    for &b in data {
                        let v: u8 = match b {
                            b'A' | b'a' => 0,
                            b'C' | b'c' => 1,
                            b'G' | b'g' => 2,
                            b'T' | b't' => 3,
                            _ => 0,
                        };
                        acc |= v << nbits;
                        nbits += 2;
                        if nbits == 8 {
                            out.push(acc);
                            acc = 0;
                            nbits = 0;
                        }
                    }
                    if nbits > 0 {
                        // 末尾不足 8 位零补齐，解码时按 recon_len 截断。
                        out.push(acc);
                    }
                    for &b in data {
                        out.push(match b {
                            b'A' | b'C' | b'G' | b'T' => 0,
                            b'a' | b'c' | b'g' | b't' => 1,
                            other => other,
                        });
                    }
                    Ok(out)
                } else {
                    let mut out = Vec::with_capacity(1 + data.len());
                    out.push(0);
                    out.extend_from_slice(data);
                    Ok(out)
                }
            }
            Codec::Fqz => fqz_encode(data),
            Codec::Monochar => {
                // 标志字节：1=全同（后随该字节），0=回退原始（防御性，保证可逆）。
                if Self::is_monochar(data) {
                    Ok(vec![1, data[0]])
                } else {
                    let mut out = Vec::with_capacity(1 + data.len());
                    out.push(0);
                    out.extend_from_slice(data);
                    Ok(out)
                }
            }
        }
    }

    /// `recon_len` 是变换前的字节数（由段头给出），用于还原 Acgt2bit 的尾部。
    pub fn decode(&self, buf: &[u8], recon_len: usize) -> GzResult<Vec<u8>> {
        match self {
            Codec::Raw => Ok(buf.to_vec()),
            Codec::Delta => {
                let mut out = Vec::with_capacity(buf.len());
                let mut prev = 0u8;
                for &d in buf {
                    let b = d.wrapping_add(prev);
                    out.push(b);
                    prev = b;
                }
                Ok(out)
            }
            Codec::Acgt2bit => {
                if buf.is_empty() {
                    return Err(GzError::Codec("Acgt2bit 数据为空".into()));
                }
                match buf[0] {
                    0 => Ok(buf[1..].to_vec()),
                    1 => {
                        const LUT: [u8; 4] = *b"ACGT";
                        let mut out = Vec::with_capacity(recon_len);
                        let body = &buf[1..];
                        for &byte in body {
                            for k in (0..4).rev() {
                                if out.len() >= recon_len {
                                    break;
                                }
                                let v = (byte >> (2 * k)) & 0x3;
                                out.push(LUT[v as usize]);
                            }
                        }
                        if out.len() != recon_len {
                            return Err(GzError::Codec(format!(
                                "Acgt2bit 还原长度不符: 期望 {recon_len}, 实际 {}",
                                out.len()
                            )));
                        }
                        Ok(out)
                    }
                    2 => {
                        // flag 2：CODEC_ACGT 等价格式还原（见 encode 侧注释）。
                        // 布局：[2][2bit 主段 ceil(recon_len/4) 字节][等长异常流 recon_len 字节]。
                        const LUT: [u8; 4] = *b"ACGT";
                        let need = recon_len.div_ceil(4);
                        if buf.len() < 1 + need {
                            return Err(GzError::Codec("Acgt2bit 异常流数据不完整".into()));
                        }
                        let packed = &buf[1..1 + need];
                        let exc = &buf[1 + need..];
                        if exc.len() != recon_len {
                            return Err(GzError::Codec(format!(
                                "Acgt2bit 异常流长度不符: 期望 {recon_len}, 实际 {}",
                                exc.len()
                            )));
                        }
                        let mut out = Vec::with_capacity(recon_len);
                        for i in 0..recon_len {
                            // LSB-first：第 i 个碱基在主段的第 i*2 位起。
                            let v = (packed[i / 4] >> ((i % 4) * 2)) & 0x3;
                            let mut c = LUT[v as usize];
                            match exc[i] {
                                0 => {}
                                1 => c = c.to_ascii_lowercase(),
                                other => c = other,
                            }
                            out.push(c);
                        }
                        Ok(out)
                    }
                    other => Err(GzError::Codec(format!("Acgt2bit 非法标志字节 {other}"))),
                }
            }
            Codec::Fqz => fqz_decode(buf, recon_len),
            Codec::Monochar => {
                if buf.is_empty() {
                    return Err(GzError::Codec("Monochar 数据为空".into()));
                }
                match buf[0] {
                    0 => Ok(buf[1..].to_vec()),
                    1 => {
                        if buf.len() < 2 {
                            return Err(GzError::Codec("Monochar 缺少字符字节".into()));
                        }
                        Ok(vec![buf[1]; recon_len])
                    }
                    other => Err(GzError::Codec(format!("Monochar 非法标志字节 {other}"))),
                }
            }
        }
    }
}

/// 启发式：若相邻字节差分的绝对值普遍较小，则 Delta 值得尝试。
fn delta_looks_helpful(data: &[u8]) -> bool {
    if data.len() < 8 {
        return false;
    }
    let mut small = 0usize;
    let mut prev = data[0];
    for &b in data.iter().skip(1) {
        let d = b.abs_diff(prev);
        if d <= 3 {
            small += 1;
        }
        prev = b;
    }
    small * 2 > data.len() // 超过一半相邻差很小 → 用差分
}

/// 启发式：数据像"质量列"——全部为可打印 ASCII（33..=126）、长度足够、且取值集中在 ≤16 个不同字节。
fn fqz_looks_helpful(data: &[u8]) -> bool {
    if data.len() < 64 {
        return false;
    }
    if !data.iter().all(|&b| (33..=126).contains(&b)) {
        return false;
    }
    let mut hist = [0u32; 256];
    for &b in data {
        hist[b as usize] += 1;
    }
    hist.iter().filter(|&&c| c > 0).count() <= 16
}

/// fqz 码本编码：取 ≤16 个最高频字节作码本，每字节映射为索引（0..n-1）或转义（n + 原字节）。
/// 输出：`n(1B) | codebook(n B) | 索引/转义序列`。对取值集中的质量列，索引序列熵更低。
fn fqz_encode(data: &[u8]) -> GzResult<Vec<u8>> {
    if data.is_empty() {
        return Ok(vec![0u8]);
    }
    let mut hist = [0u32; 256];
    for &b in data {
        hist[b as usize] += 1;
    }
    let mut vals: Vec<(u32, u8)> =
        hist.iter().enumerate().filter(|(_, &c)| c > 0).map(|(b, &c)| (c, b as u8)).collect();
    // 频率降序；同频按字节升序，保证编解码确定性。
    vals.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    let n = vals.len().min(16);
    let codebook: Vec<u8> = vals[..n].iter().map(|&(_, b)| b).collect();
    let mut idx_of = [255u8; 256];
    for (i, &b) in codebook.iter().enumerate() {
        idx_of[b as usize] = i as u8;
    }
    let esc = n as u8;
    let mut out = Vec::with_capacity(1 + n + data.len());
    out.push(n as u8);
    out.extend_from_slice(&codebook);
    for &b in data {
        let ix = idx_of[b as usize];
        if ix != 255 {
            out.push(ix);
        } else {
            out.push(esc);
            out.push(b);
        }
    }
    Ok(out)
}

/// fqz 解码：读码本，按索引/转义还原原字节流（长度由 recon_len 给出）。
fn fqz_decode(buf: &[u8], recon_len: usize) -> GzResult<Vec<u8>> {
    if buf.is_empty() {
        return Err(GzError::Codec("fqz 数据为空".into()));
    }
    let n = buf[0] as usize;
    if n > 16 || 1 + n > buf.len() {
        return Err(GzError::Codec(format!("fqz 码本长度非法: {n}")));
    }
    let codebook = &buf[1..1 + n];
    let esc = n as u8;
    let mut out = Vec::with_capacity(recon_len);
    let mut p = 1 + n;
    while out.len() < recon_len {
        if p >= buf.len() {
            return Err(GzError::Codec("fqz 数据被截断".into()));
        }
        let c = buf[p];
        p += 1;
        if c == esc {
            if p >= buf.len() {
                return Err(GzError::Codec("fqz 转义缺原字节".into()));
            }
            out.push(buf[p]);
            p += 1;
        } else {
            if (c as usize) >= n {
                return Err(GzError::Codec(format!("fqz 索引越界: {c}")));
            }
            out.push(codebook[c as usize]);
        }
    }
    if out.len() != recon_len {
        return Err(GzError::Codec(format!("fqz 还原长度不符: 期望 {recon_len}")));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rt(codec: Codec, data: &[u8]) {
        let enc = codec.encode(data).unwrap();
        let dec = codec.decode(&enc, data.len()).unwrap();
        assert_eq!(dec, data);
    }

    #[test]
    fn delta_roundtrip() {
        rt(Codec::Delta, b"!!!!!!!!!!\"\"\"\"##");
        rt(Codec::Delta, &[]);
        rt(Codec::Delta, &[0, 255, 1, 200]);
    }

    #[test]
    fn acgt_roundtrip_all_lengths() {
        for n in 0..40 {
            let s: Vec<u8> = (0..n)
                .map(|i| match i % 4 {
                    0 => b'A',
                    1 => b'C',
                    2 => b'G',
                    _ => b'T',
                })
                .collect();
            rt(Codec::Acgt2bit, &s);
        }
    }

    #[test]
    fn acgt_fallback_when_non_acgt() {
        // 异常占比 >5% 时 pick 不会选 Acgt2bit，但即便手动调用也应可逆（走回退分支）。
        rt(Codec::Acgt2bit, b"ACGTNACGT");
    }

    #[test]
    fn acgt2bit_exception_stream_roundtrip() {
        // CODEC_ACGT 等价格式（flag 2）：稀疏 N/小写/IUPAC 混合。
        let mut s: Vec<u8> = b"ACGT".iter().cycle().take(200).copied().collect();
        s[10] = b'N';
        s[50] = b'n';
        s[99] = b'a';
        s[199] = b'R';
        let enc = Codec::Acgt2bit.encode(&s).unwrap();
        assert_eq!(enc[0], 2, "异常 ≤5% 应走 flag-2 异常流路径");
        let dec = Codec::Acgt2bit.decode(&enc, s.len()).unwrap();
        assert_eq!(dec, s);
        // 全小写 → 也走异常流（全 1），往返一致
        let lower = b"acgtacgtacgt";
        let enc = Codec::Acgt2bit.encode(lower).unwrap();
        assert_eq!(enc[0], 2);
        assert_eq!(Codec::Acgt2bit.decode(&enc, lower.len()).unwrap(), lower);
        // 非 4 倍数长度（主段末尾零补齐路径）
        let odd = b"ACGTNACG";
        let enc = Codec::Acgt2bit.encode(odd).unwrap();
        assert_eq!(Codec::Acgt2bit.decode(&enc, odd.len()).unwrap(), odd);
    }

    #[test]
    fn pick_accepts_sparse_exceptions() {
        // 异常 ≤5%：pick 选 Acgt2bit（mouse 场景：30M 碱基仅 139 个 N）。
        let mut s: Vec<u8> = b"ACGT".iter().cycle().take(1000).copied().collect();
        s[500] = b'N';
        assert_eq!(Codec::pick(&s), Codec::Acgt2bit);
        // 异常 >5%：不选 Acgt2bit
        let mut t: Vec<u8> = b"ACGT".iter().cycle().take(100).copied().collect();
        for x in t.iter_mut().take(10) {
            *x = b'N';
        }
        assert_ne!(Codec::pick(&t), Codec::Acgt2bit);
    }

    #[test]
    fn pick_rejects_binary_sections() {
        // 域门回归（paired R2 SEQ 段实测踩坑）：二进制结构段即使碱基占比 >95%
        // 也不得进 Acgt2bit——异常流标记值 0/1 与原始字节 0x00/0x01 冲突会有损。
        // 形态：[0x02 flag][每记录 0x00 kind + varint(len) + bases]×N。
        let mut s = vec![0x02u8];
        for i in 0..3000 {
            s.push(0x00);
            s.push(80);
            for j in 0..80 {
                s.push(b"ACGT"[(i + j) % 4]);
            }
        }
        assert_ne!(Codec::pick(&s), Codec::Acgt2bit);
        // 0x01 字节同样拒绝
        let mut u: Vec<u8> = b"ACGTACGTACGTX".to_vec();
        u[10] = 0x01;
        assert_ne!(Codec::pick(&u), Codec::Acgt2bit);
        // IUPAC 简并码（genozip _acgt_encode 表域）允许
        let mut v: Vec<u8> = b"ACGT".iter().cycle().take(1000).copied().collect();
        v[100] = b'R';
        v[200] = b'n';
        assert_eq!(Codec::pick(&v), Codec::Acgt2bit);
        rt(Codec::Acgt2bit, &v);
    }

    #[test]
    fn pick_chooses_acgt_for_pure_dna() {
        assert_eq!(Codec::pick(b"ACGTACGTACGT"), Codec::Acgt2bit);
    }

    #[test]
    fn fqz_roundtrip_varied() {
        // 集中质量（Q30/Q42/Q40 混合）
        let mut q = Vec::new();
        for i in 0..500 {
            q.push(match i % 3 {
                0 => b'?',
                1 => b'K',
                _ => b'I',
            });
        }
        rt(Codec::Fqz, &q);
        // 含转义（码本外字节）
        let mut q2 = q.clone();
        for i in (0..q2.len()).step_by(37) {
            q2[i] = b'!';
        }
        rt(Codec::Fqz, &q2);
        rt(Codec::Fqz, &[]);
    }

    #[test]
    fn monochar_roundtrip() {
        rt(Codec::Monochar, b"DDDDDDDDDD");
        rt(Codec::Monochar, b"A");
        rt(Codec::Monochar, b"\x00\x00\x00");
        // 非全同 → 回退原始路径，仍可逆
        rt(Codec::Monochar, b"AB");
        rt(Codec::Monochar, &[]);
        // pick：全同字节优先于 acgt2bit/fqz
        assert_eq!(Codec::pick(b"AAAA"), Codec::Monochar);
        assert_eq!(Codec::pick(b"DDDD"), Codec::Monochar);
        assert_eq!(Codec::pick(b"ACGT"), Codec::Acgt2bit);
    }

    #[test]
    fn pick_chooses_fqz_for_concentrated_quality() {
        let q: Vec<u8> = (0..200).map(|i| if i % 2 == 0 { b'K' } else { b'I' }).collect();
        assert_eq!(Codec::pick(&q), Codec::Fqz);
    }

    #[test]
    fn fqz_container_roundtrip_concentrated_quality() {
        // 端到端：集中质量的 FASTQ 经容器往返字节级一致（QUAL 段应被 pick 为 fqz）。
        use crate::compress::Strategy;
        use crate::container::{self, CompressOptions};
        use crate::parse::fastq::Fastq;
        let mut raw = Vec::new();
        for i in 0..2000 {
            let q: Vec<u8> = (0..64)
                .map(|j| {
                    if (i + j) % 5 == 0 {
                        b'!'
                    } else if (i + j) % 2 == 0 {
                        b'K'
                    } else {
                        b'I'
                    }
                })
                .collect();
            raw.extend_from_slice(b"@r");
            raw.extend_from_slice(i.to_string().as_bytes());
            raw.extend_from_slice(
                b"\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\n",
            );
            raw.extend_from_slice(&q);
            raw.push(b'\n');
        }
        let opts = CompressOptions {
            vblock_bytes: 1 << 20,
            strategy: Strategy::Auto,
            level: 6,
            threads: 0,
            checksum: true,
            reference: None,
            embed_reference: false,
            fast: false,
            max_ratio: false,
        };
        let c = container::compress(&raw, &Fastq, &opts).unwrap();
        assert_eq!(container::decompress(&c).unwrap(), raw);
    }
}
