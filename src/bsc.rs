//! libbsc FFI 封装——上下文混合压缩器（BWT + QLFC），供 QUAL/TAGS 这类高熵列使用。
//!
//! libbsc（Apache-2.0，vendored 在 `bsc/` 目录，见 `bsc/README.md`）是 C++ 库；本模块只把
//! `bsc_init / bsc_compress / bsc_store / bsc_block_info / bsc_decompress` 包成安全 Rust 接口。
//! 构建与 CPU 策略见 `build.rs`：**可移植基线**（无 `-march`/无 OpenMP/无 CUDA），
//! 一份二进制跑遍各架构，压缩率与 AVX2 构建一致。
//!
//! 线程：libbsc 未启用 OpenMP → 单次调用单线程；grz 的 rayon 已跨 VBlock 并行，
//! 各 section 的压缩/解压互相独立，可被多线程并发调用（libbsc 每次调用自管内存，无共享可变状态）。

use crate::error::{GzError, GzResult};
use std::sync::OnceLock;

/// 原始 FFI 声明 + 常量（对应 `bsc/libbsc.h`）。
mod sys {
    pub const HEADER_SIZE: i32 = 28;
    pub const NO_ERROR: i32 = 0;
    /// 回退逻辑对 `clen <= 0` 一律 store，不单独分支此码；保留以完整对照 libbsc.h。
    #[allow(dead_code)]
    pub const NOT_COMPRESSIBLE: i32 = -3;
    pub const BLOCKSORTER_BWT: i32 = 1;
    pub const CODER_QLFC_ADAPTIVE: i32 = 2;
    pub const FEATURE_FASTMODE: i32 = 1;

    extern "C" {
        pub fn bsc_init(features: i32) -> i32;
        #[allow(clippy::too_many_arguments)]
        pub fn bsc_compress(
            input: *const u8,
            output: *mut u8,
            n: i32,
            lzp_hash_size: i32,
            lzp_min_len: i32,
            block_sorter: i32,
            coder: i32,
            features: i32,
        ) -> i32;
        pub fn bsc_store(input: *const u8, output: *mut u8, n: i32, features: i32) -> i32;
        pub fn bsc_block_info(
            header: *const u8,
            header_size: i32,
            block_size: *mut i32,
            data_size: *mut i32,
            features: i32,
        ) -> i32;
        pub fn bsc_decompress(
            input: *const u8,
            input_size: i32,
            output: *mut u8,
            output_size: i32,
            features: i32,
        ) -> i32;
    }
}

/// 压缩参数（固定；在真实 QUAL/TAGS 段数据上验证，见 `docs/EVALUATION.md`）。
/// LZP 预处理：哈希表 log2 规模 / 最小匹配长度。R9：对齐 genozip 调用参数
/// （codec_bsc.c：hash 16 / min 128；grz 旧值 15/72 为 libbsc 缺省附近自定）。
const LZP_HASH: i32 = 16;
const LZP_MIN: i32 = 128;
/// 运行特性：仅 FASTMODE。未启用 OpenMP → 单线程；并行交给 grz rayon 跨 VBlock。
const FEATURES: i32 = sys::FEATURE_FASTMODE;

static INIT: OnceLock<i32> = OnceLock::new();

/// 幂等初始化（libbsc 要求任何调用前先 `bsc_init`）。OnceLock 保证只跑一次。
fn ensure_init() -> GzResult<()> {
    let rc = *INIT.get_or_init(|| unsafe { sys::bsc_init(FEATURES) });
    if rc == sys::NO_ERROR {
        Ok(())
    } else {
        Err(GzError::Codec(format!("bsc_init 失败: rc={rc}")))
    }
}

/// 用 libbsc 压缩一个内存块，返回完整压缩块（含 28B 头，自描述、可直接喂 [`decompress`]）。
///
/// libbsc 判定不可压（`NOT_COMPRESSIBLE`）时回退 [`bsc_store`] 原样存储——保证本压缩器
/// “只会更小、不会失败”（极端 OOM 除外）。`level` 不入参：libbsc 用固定参数建模。
pub fn compress(data: &[u8]) -> GzResult<Vec<u8>> {
    ensure_init()?;
    let n = data.len();
    if n > i32::MAX as usize {
        return Err(GzError::Codec(format!(
            "libbsc 单块上限 2GiB，实际 {n} 字节（section 不应这么大）"
        )));
    }
    let ni = n as i32;
    // 输出上界 = n + 头（libbsc 契约）；多留 64B 余量。
    let mut out = vec![0u8; n + sys::HEADER_SIZE as usize + 64];
    let clen = unsafe {
        sys::bsc_compress(
            data.as_ptr(),
            out.as_mut_ptr(),
            ni,
            LZP_HASH,
            LZP_MIN,
            sys::BLOCKSORTER_BWT,
            sys::CODER_QLFC_ADAPTIVE,
            FEATURES,
        )
    };
    if clen > 0 {
        out.truncate(clen as usize);
        return Ok(out);
    }
    // 不可压（或异常）→ 原样存储，永不失败（除非 OOM）。
    let slen = unsafe { sys::bsc_store(data.as_ptr(), out.as_mut_ptr(), ni, FEATURES) };
    if slen <= 0 {
        return Err(GzError::Codec(format!(
            "libbsc compress/store 失败: rc={slen}"
        )));
    }
    out.truncate(slen as usize);
    Ok(out)
}

/// 解压 [`compress`] 产出的一个 libbsc 块（输入须含完整 28B 头）。
pub fn decompress(compressed: &[u8]) -> GzResult<Vec<u8>> {
    ensure_init()?;
    if compressed.len() < sys::HEADER_SIZE as usize {
        return Err(GzError::Codec("libbsc 块截断（头不完整）".into()));
    }
    let mut block_size = 0i32;
    let mut data_size = 0i32;
    let rc = unsafe {
        sys::bsc_block_info(
            compressed.as_ptr(),
            sys::HEADER_SIZE,
            &mut block_size,
            &mut data_size,
            FEATURES,
        )
    };
    if rc != sys::NO_ERROR {
        return Err(GzError::Codec(format!("libbsc block_info 失败: rc={rc}")));
    }
    if data_size < 0 {
        return Err(GzError::Codec(format!("libbsc data_size 异常: {data_size}")));
    }
    let mut out = vec![0u8; data_size as usize];
    let rc = unsafe {
        sys::bsc_decompress(
            compressed.as_ptr(),
            compressed.len() as i32,
            out.as_mut_ptr(),
            data_size,
            FEATURES,
        )
    };
    if rc != sys::NO_ERROR {
        return Err(GzError::Codec(format!("libbsc decompress 失败: rc={rc}")));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_small() {
        let data = b"ACGT".repeat(1000);
        let c = compress(&data).unwrap();
        assert_eq!(decompress(&c).unwrap(), data);
    }

    #[test]
    fn roundtrip_quality_like() {
        // 模拟 Phred 质量字节（33..126）+ 一些重复结构。
        let mut data = Vec::new();
        for i in 0..200_000u32 {
            data.push((33 + (i * 7 % 90)) as u8);
        }
        let c = compress(&data).unwrap();
        assert_eq!(decompress(&c).unwrap(), data);
    }

    #[test]
    fn incompressible_falls_back_to_store() {
        // 高熵随机数据：libbsc 应判不可压 → store 回退，往返仍无损。
        let mut data = vec![0u8; 50_000];
        let mut x = 0x1234_5678u32;
        for b in data.iter_mut() {
            x = x.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            *b = (x >> 24) as u8;
        }
        let c = compress(&data).unwrap();
        assert_eq!(decompress(&c).unwrap(), data);
    }

    #[test]
    fn concurrent_roundtrip() {
        // 模拟 rayon 多线程并发调用：各线程独立压缩/解压，校验无串扰。
        let jobs: Vec<Vec<u8>> = (0..8)
            .map(|t| (0..100_000u32).map(|i| ((i + t) % 90 + 33) as u8).collect())
            .collect();
        let handles: Vec<_> = jobs
            .into_iter()
            .map(|data| {
                std::thread::spawn(move || {
                    let c = compress(&data).unwrap();
                    assert_eq!(decompress(&c).unwrap(), data);
                })
            })
            .collect();
        for h in handles {
            h.join().unwrap();
        }
    }
}