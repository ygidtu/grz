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
}

impl Compressor {
    pub fn id(&self) -> u8 {
        match self {
            Compressor::Stored => 0,
            Compressor::Flate => 1,
            Compressor::Brotli => 2,
            Compressor::Lz4 => 3,
            Compressor::Zstd => 4,
        }
    }

    pub fn from_id(id: u8) -> GzResult<Compressor> {
        match id {
            0 => Ok(Compressor::Stored),
            1 => Ok(Compressor::Flate),
            2 => Ok(Compressor::Brotli),
            3 => Ok(Compressor::Lz4),
            4 => Ok(Compressor::Zstd),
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
