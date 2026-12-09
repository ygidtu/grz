//! 原始字节流直通 codec（`--gz-identity` 模式）。
//!
//! 动机：genozip 对 `.fq.gz` 输入整体压缩原始字节流，解压还原原文件
//! 字节级一致（文件级 md5 不变）。grz 默认路径拆 gzip 容器做列式记录
//! 编码（比率更好），但解压产物是重新 gzip 的容器——gzip 头元数据
//! （mtime 等）不同 → 文件级 md5 变（内容 md5 不变，见 EVALUATION §8.5）。
//! 本 codec 提供用户可选的"牺牲比率换字节同一"：输入文件**整个字节流**
//! 原样入容器（通用压缩器压），解压还原即原文件字节。
//!
//! 特性与限制：
//! - 比率为通用字节流压缩量级（deflate 流本身已是压缩产物，再压空间有限）；
//! - 与参考模式（-r/-R）不兼容（CLI 层冲突拦截）；
//! - 解压端零参数（容器 format_id 自描述），产物 = 原文件字节；
//! - 与格式无关：任何 .gz 输入（FASTQ/VCF）均可用；BAM 暂不接入。

use super::{FormatCodec, SectionData, VblockSpan};
use crate::error::{GzError, GzResult};

/// 直通段：单段承载 VBlock 全部字节。
pub const RAW_BLOB: u8 = 0;

/// 原始字节流直通编解码器（无状态）。
#[derive(Debug, Default, Clone, Copy)]
pub struct Raw;

impl FormatCodec for Raw {
    fn format_id(&self) -> u8 {
        crate::container::FORMAT_RAW
    }

    fn name(&self) -> &'static str {
        "RAW(直通)"
    }

    /// 无记录边界概念：按字节数切块（`max_bytes` 上限）。
    /// 数据不足一块且未到末尾 → 等待更多输入（与文本路径同语义，
    /// 避免把每次 read 的 64KB 当一个小 VBlock）。
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        if buf.is_empty() {
            return Ok(VblockSpan { bytes: 0, records: 0 });
        }
        let bytes = buf.len().min(max_bytes.max(1));
        if bytes < max_bytes && !final_chunk {
            return Ok(VblockSpan { bytes: 0, records: 0 });
        }
        // records 字段对直通无意义，置 1（容器元数据展示用）
        Ok(VblockSpan { bytes, records: 1 })
    }

    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        Ok(vec![SectionData {
            kind: RAW_BLOB,
            data: raw.to_vec(),
        }])
    }

    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        if sections.len() != 1 || sections[0].kind != RAW_BLOB {
            return Err(GzError::Codec(format!(
                "RAW 直通段结构异常: {} 段（应为 1 段 kind={}）",
                sections.len(),
                RAW_BLOB
            )));
        }
        Ok(sections[0].data.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse::{FormatCodec, VblockSpan};

    #[test]
    fn raw_scan_vblock_byte_slicing() {
        let r = Raw;
        let data: Vec<u8> = (0..1000u32).map(|i| (i % 251) as u8).collect();
        // 不足一块且非末尾 → 等待
        assert_eq!(r.scan_vblock(&data[..500], 1000, false).unwrap(), VblockSpan { bytes: 0, records: 0 });
        // 满块 → 切 max_bytes
        assert_eq!(r.scan_vblock(&data, 600, false).unwrap(), VblockSpan { bytes: 600, records: 1 });
        // 末尾 → 剩余全收
        assert_eq!(r.scan_vblock(&data[..300], 1000, true).unwrap(), VblockSpan { bytes: 300, records: 1 });
        // 空输入
        assert_eq!(r.scan_vblock(&[], 1000, true).unwrap(), VblockSpan { bytes: 0, records: 0 });
    }

    #[test]
    fn raw_sections_roundtrip_and_reject() {
        let r = Raw;
        let data: Vec<u8> = (0..5000u32).map(|i| (i * 7 % 256) as u8).collect();
        let secs = r.to_sections(&data).unwrap();
        assert_eq!(secs.len(), 1);
        assert_eq!(secs[0].kind, RAW_BLOB);
        assert_eq!(r.from_sections(&secs).unwrap(), data);
        // 结构异常拒绝
        assert!(r.from_sections(&[]).is_err());
        let mut bad = secs.clone();
        bad[0].kind = 9;
        assert!(r.from_sections(&bad).is_err());
    }
}