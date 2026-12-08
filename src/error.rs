//! 错误类型与退出码。
//!
//! 退出码借鉴 genozip 的语义（EXIT_OK / EXIT_INVALID_GENOZIP_FILE / EXIT_STREAM / EXIT_GENERAL_ERROR），
//! 并补充 sysexits 风格的参数错误码，便于脚本判断。
use thiserror::Error;

/// 库层统一错误类型。
#[derive(Error, Debug)]
pub enum GzError {
    #[error("I/O 错误: {0}")]
    Io(#[from] std::io::Error),

    #[error("非法的 genozip-rs 文件: {0}")]
    InvalidFile(String),

    #[error("容器校验失败 @ {location}: 期望 crc32={expected:08x}, 实际={actual:08x}")]
    Checksum { location: String, expected: u32, actual: u32 },

    #[error(
        "数据完整性校验失败: 解压后摘要与头部记录不一致 (期望 {expected:016x}, 实际 {actual:016x})"
    )]
    Integrity { expected: u64, actual: u64 },

    #[error("不支持的格式: {0}")]
    UnsupportedFormat(String),

    #[error("解压需要参考基因组: {0}")]
    NeedsReference(String),

    #[error("解析错误 @ 第 {line} 行: {message}")]
    Parse { line: usize, message: String },

    #[error("genotype 非法: {0}")]
    Genotype(String),

    #[error("SAM/BAM 字段非法: {0}")]
    AlignmentField(String),

    #[error("BAM/BGZF 二进制解码错误: {0}")]
    Binary(String),

    #[error("资源/内存错误: {0}")]
    Resource(String),

    #[error("编解码错误: {0}")]
    Codec(String),

    #[error("输出文件已存在（使用 --force 覆盖）: {0}")]
    OutputExists(String),

    #[error("内容 md5 与清单 {} 不符: 期望 {}, 实际 {}（数据或清单可能损坏/被篡改）", .sidecar, .expected, .actual)]
    Md5Mismatch { sidecar: String, expected: String, actual: String },
}

pub type GzResult<T> = Result<T, GzError>;

/// 进程退出码。
pub mod exit {
    pub const OK: i32 = 0;
    pub const GENERAL_ERROR: i32 = 1;
    pub const INVALID_GENOZIP_FILE: i32 = 2;
    pub const STREAM: i32 = 3;
    pub const BAD_ARGS: i32 = 64; // sysexits EX_USAGE
}

impl GzError {
    /// 将错误映射为进程退出码。
    pub fn exit_code(&self) -> i32 {
        match self {
            GzError::InvalidFile(_)
            | GzError::Checksum { .. }
            | GzError::Integrity { .. }
            | GzError::Binary(_)
            | GzError::NeedsReference(_)
            | GzError::Md5Mismatch { .. } => exit::INVALID_GENOZIP_FILE,
            GzError::Io(_) => exit::STREAM,
            _ => exit::GENERAL_ERROR,
        }
    }
}
