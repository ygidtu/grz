//! 通用压缩层（"compressor"）——对应 genozip 的 BSC/LZMA 等通用块压缩器。
//!
//! 这里用纯 Rust 实现，便于无 C 工具链环境编译：Stored / Flate(deflate) / Brotli / Lz4。
//! `Auto` 会逐个尝试并选择最小的输出（借鉴 genozip 的“择优压缩”思想）。
use crate::error::{GzError, GzResult};
use brotli::{CompressorWriter, Decompressor};
use flate2::read::DeflateDecoder;
use std::io::{Read, Write};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compressor {
    Stored,
    Flate,
    Brotli,
    Lz4,
    Zstd,
    /// xz 容器（liblzma）。压缩慢于 zstd/brotli，但列式数据上比率显著更优
    /// （实测 ORF FASTQ：列式+LZMA-9e 5.18 MiB < 裸 LZMA-9e 5.75 MiB < 2bit+brotli 9.08 MiB）。
    Lzma,
    /// bzip2 容器（BWT + Huffman）。与 LZMA 互补：质量/标签类列上实测更优
    /// （BAM QUAL +13%、TAGS +38%、FASTQ QUAL +7~11%），SEQ/NAME 类则 LZMA 更优。
    Bzip2,
    /// libbsc 上下文混合压缩器（BWT + QLFC，Apache-2.0，vendored 于 `bsc/`）。
    /// QUAL/TAGS 这类高熵列上显著优于 bzip2/lzma（实测 rn_sample：QUAL −16.7%、TAGS −9.7%）；
    /// SEQ/READ_NAME 等字典型列上不如 LZMA，故 container 仅在 QUAL/TAGS 段挂载（见
    /// `container::bsc_eligible`）。单线程（未启用 OpenMP），并行交给 rayon 跨 VBlock；
    /// `level` 被忽略（libbsc 用固定参数建模）。
    Bsc,
    /// SEQ 专用模型（T2.3）：局部 order-k 上下文模型 + range 编码（商用熵阶段）。
    /// 实测（rep.bam）：长程重复结构上局部上下文弱于 LZMA 匹配（交叉熵 1.85 vs 0.50 bits/碱基，
    /// 见 dnamodel 模块与测量记录）；作为 SEQ_PACKED 候选参与择优，由管线逐文件裁决。
    DnaCtx,
}

impl Compressor {
    pub fn id(&self) -> u8 {
        match self {
            Compressor::Stored => 0,
            Compressor::Flate => 1,
            Compressor::Brotli => 2,
            Compressor::Lz4 => 3,
            Compressor::Zstd => 4,
            Compressor::Lzma => 5,
            Compressor::Bzip2 => 6,
            Compressor::Bsc => 7,
            Compressor::DnaCtx => 8,
        }
    }

    pub fn from_id(id: u8) -> GzResult<Compressor> {
        match id {
            0 => Ok(Compressor::Stored),
            1 => Ok(Compressor::Flate),
            2 => Ok(Compressor::Brotli),
            3 => Ok(Compressor::Lz4),
            4 => Ok(Compressor::Zstd),
            5 => Ok(Compressor::Lzma),
            6 => Ok(Compressor::Bzip2),
            7 => Ok(Compressor::Bsc),
            8 => Ok(Compressor::DnaCtx),
            _ => Err(GzError::InvalidFile(format!("未知 compressor id={id}"))),
        }
    }

    pub fn parse(name: &str) -> GzResult<Compressor> {
        match name.to_ascii_lowercase().as_str() {
            "stored" | "none" => Ok(Compressor::Stored),
            "flate" | "gzip" | "deflate" => Ok(Compressor::Flate),
            "brotli" | "br" => Ok(Compressor::Brotli),
            "lz4" => Ok(Compressor::Lz4),
            "zstd" | "zst" => Ok(Compressor::Zstd),
            "lzma" | "xz" => Ok(Compressor::Lzma),
            "bzip2" | "bz2" => Ok(Compressor::Bzip2),
            "bsc" | "libbsc" => Ok(Compressor::Bsc),
            "dnactx" | "dna" => Ok(Compressor::DnaCtx),
            other => Err(GzError::Codec(format!("未知压缩器: {other}"))),
        }
    }

    pub fn encode(&self, data: &[u8], level: u32) -> GzResult<Vec<u8>> {
        match self {
            Compressor::Stored => Ok(data.to_vec()),
            Compressor::Flate => {
                // libdeflate：比 miniz_oxide 快 2–5× 的 raw deflate；输出仍为标准 raw deflate，
                // 由 flate2::DeflateDecoder 解压（格式兼容，旧文件可读）。
                let lvl = libdeflater::CompressionLvl::new(level.clamp(1, 12) as i32)
                    .unwrap_or_else(|_| libdeflater::CompressionLvl::fastest());
                let mut c = libdeflater::Compressor::new(lvl);
                let mut out = vec![0u8; c.deflate_compress_bound(data.len())];
                let n = c
                    .deflate_compress(data, &mut out)
                    .map_err(|e| GzError::Codec(format!("libdeflate 压缩失败: {e:?}")))?;
                out.truncate(n);
                Ok(out)
            }
            Compressor::Brotli => {
                // brotli: quality 0..=11, lgwin 10..=24
                let q = level.clamp(0, 11);
                let mut out = Vec::new();
                {
                    let mut w = CompressorWriter::new(&mut out, 4096, q, 22);
                    w.write_all(data)?;
                }
                Ok(out)
            }
            Compressor::Lz4 => Ok(lz4_flex::compress_prepend_size(data)),
            Compressor::Zstd => {
                // zstd：内含 FSE(tANS)+HUF 熵编码与匹配，压缩率显著高于 flate，解压快。
                let lv = level.clamp(1, 19) as i32;
                zstd::encode_all(std::io::Cursor::new(data), lv)
                    .map_err(|e| GzError::Codec(format!("zstd 压缩失败: {e}")))
            }
            Compressor::Lzma => {
                // liblzma（与 xz CLI 同库）。慢于 zstd/brotli，但列式数据上比率最优。
                // 注意 preset≥9 时单流压缩内存 ~700MB——并行下多流并存，container 层
                // 已将 auto 试探的 LZMA 档位钳制在 6（内存安全）。
                let mut e = xz2::write::XzEncoder::new(Vec::new(), level.clamp(0, 9));
                e.write_all(data)?;
                e.finish().map_err(|err| GzError::Codec(format!("lzma 压缩失败: {err}")))
            }
            Compressor::Bzip2 => {
                // libbz2（BWT+Huffman）。质量/标签列上与 LZMA 互补（实测 QUAL +13%）。
                // 内存占用小（块 900KB），并行安全；级别 1-9，6 与 9 比率差 <0.5%。
                let mut e = bzip2::write::BzEncoder::new(
                    Vec::new(),
                    bzip2::Compression::new(level.clamp(1, 9)),
                );
                e.write_all(data)?;
                e.finish().map_err(|err| GzError::Codec(format!("bzip2 压缩失败: {err}")))
            }
            // libbsc：level 不入参（固定参数建模）；不可压时内部回退 store，只会更小不会失败。
            Compressor::Bsc => crate::bsc::compress(data),
            // SEQ 专用模型：level 不入参（固定 order-2）；任何输入都可编码（模型对任意 nibble 流有效）。
            Compressor::DnaCtx => Ok(crate::dnamodel::compress_dna(data)),
        }
    }

    pub fn decode(&self, buf: &[u8]) -> GzResult<Vec<u8>> {
        match self {
            Compressor::Stored => Ok(buf.to_vec()),
            Compressor::Flate => {
                let mut dec = DeflateDecoder::new(buf);
                let mut out = Vec::new();
                dec.read_to_end(&mut out)?;
                Ok(out)
            }
            Compressor::Brotli => {
                let mut dec = Decompressor::new(buf, 4096);
                let mut out = Vec::new();
                dec.read_to_end(&mut out)?;
                Ok(out)
            }
            Compressor::Lz4 => lz4_flex::decompress_size_prepended(buf)
                .map_err(|e| GzError::Codec(format!("lz4 解压失败: {e}"))),
            Compressor::Zstd => zstd::decode_all(std::io::Cursor::new(buf))
                .map_err(|e| GzError::Codec(format!("zstd 解压失败: {e}"))),
            Compressor::Lzma => {
                let mut d = xz2::read::XzDecoder::new(buf);
                let mut out = Vec::new();
                d.read_to_end(&mut out)
                    .map_err(|e| GzError::Codec(format!("lzma 解压失败: {e}")))?;
                Ok(out)
            }
            Compressor::Bzip2 => {
                let mut d = bzip2::read::BzDecoder::new(buf);
                let mut out = Vec::new();
                d.read_to_end(&mut out)
                    .map_err(|e| GzError::Codec(format!("bzip2 解压失败: {e}")))?;
                Ok(out)
            }
            Compressor::Bsc => crate::bsc::decompress(buf),
            Compressor::DnaCtx => crate::dnamodel::decompress_dna(buf)
                .ok_or_else(|| GzError::Codec("DNA 上下文模型解码失败".into())),
        }
    }
}

/// 压缩选择策略。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strategy {
    Fixed(Compressor),
    Auto,
}

impl Strategy {
    pub fn parse(name: &str) -> GzResult<Strategy> {
        if name.eq_ignore_ascii_case("auto") {
            Ok(Strategy::Auto)
        } else {
            Ok(Strategy::Fixed(Compressor::parse(name)?))
        }
    }

    /// 返回 (选中的压缩器, 压缩字节)。Auto 会择优。
    pub fn compress(&self, data: &[u8], level: u32) -> GzResult<(Compressor, Vec<u8>)> {
        match self {
            Strategy::Fixed(c) => Ok((*c, c.encode(data, level)?)),
            Strategy::Auto => {
                let candidates = [
                    Compressor::Stored,
                    Compressor::Flate,
                    Compressor::Brotli,
                    Compressor::Lz4,
                    Compressor::Zstd,
                    Compressor::Lzma,
                    Compressor::Bzip2,
                ];
                let mut best: Option<(Compressor, Vec<u8>)> = None;
                for c in candidates {
                    let out = c.encode(data, level)?;
                    if best.as_ref().map_or(true, |(_, b)| out.len() < b.len()) {
                        best = Some((c, out));
                    }
                }
                Ok(best.unwrap())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_compressor_roundtrip() {
        let data = b"ACGTACGTACGTACGTACGTACGTACGT quality !!!!IIII hello hello hello";
        for c in [
            Compressor::Stored,
            Compressor::Flate,
            Compressor::Brotli,
            Compressor::Lz4,
            Compressor::Zstd,
            Compressor::Lzma,
            Compressor::Bzip2,
        ] {
            let enc = c.encode(data, 6).unwrap();
            let dec = c.decode(&enc).unwrap();
            assert_eq!(dec, data, "compressor {c:?} roundtrip");
        }
    }

    #[test]
    fn auto_picks_smallest() {
        let data = vec![b'A'; 10_000];
        let (c, enc) = Strategy::Auto.compress(&data, 6).unwrap();
        assert!(
            enc.len() < data.len() / 10,
            "auto should compress repetitive data: {c:?} {} bytes",
            enc.len()
        );
    }
}
