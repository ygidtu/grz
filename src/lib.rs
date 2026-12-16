//! genozip-rs —— 教学用基因组数据压缩库。
//!
//! 分层：
//! - [`error`]    错误与退出码
//! - [`varint`]   变长整数
//! - [`coder`]    字段级可逆变换（专用编码层）
//! - [`compress`] 通用块压缩（可插拔 + 择优）
//! - [`parse`]    格式解析与列式转置（FASTQ 已实现；SAM/VCF 见计划）
//! - [`container`] 自研 .grz 容器 + 压缩/解压/校验/元数据编排
//! - [`progress`] 可选 IO 进度条（`-v` 启用，自动降级）
pub mod aligner;
pub mod bsc;
pub mod coder;
pub mod compress;
pub mod container;
pub mod dnamodel;
pub mod error;
pub mod gzreader;
pub mod parse;
pub mod pbwt;
pub mod progress;
pub mod reference;
pub mod synth;
pub mod varint;

pub use container::{CompressOptions, FileMeta, VerifyReport};
pub use error::{GzError, GzResult};
