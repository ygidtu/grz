//! `gz` —— 命令行入口（compress / decompress / verify / info），流式 + 并行。
use clap::{Parser, Subcommand};
use genozip_rs::gzreader::PrefetchGzReader;
use genozip_rs::compress::Strategy;
use genozip_rs::container::{self, CompressOptions, Stats};
use genozip_rs::error::{exit, GzError, GzResult};
use genozip_rs::parse::bam::{self, BgzfReader};
use genozip_rs::parse::FormatCodec;
use genozip_rs::progress::{self, IoProgress};
use genozip_rs::reference::Reference;
use std::fs::File;
use std::io::{stdin, stdout, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[derive(Parser)]
#[command(
    name = "grz",
    version,
    about = "教学用基因组数据压缩/解压工具（VCF/BAM/SAM/FASTQ，借鉴 genozip 思想，自研 .grz 格式）"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[arg(short, long, global = true, action = clap::ArgAction::Count)]
    verbose: u8,
    #[arg(short, long, global = true)]
    quiet: bool,
}

#[derive(Subcommand)]
enum Cmd {
    Compress(CompressArgs),
    /// 从 .grz 解压（文本默认输出 gzip；`-p/--plain-text` 输出纯文本；BAM 恒为 BGZF）
    Decompress(DecompressArgs),
    /// 校验 .grz 完整性（解码 + 摘要比对）
    Verify(VerifyArgs),
    /// 显示 .grz 元数据（genols 风格）
    Info(InfoArgs),
}

#[derive(clap::Args)]
struct CompressArgs {
    input: PathBuf,
    /// paired-end 第二个输入（R2）；与 `--paired` 一起使用
    input2: Option<PathBuf>,
    /// 将 paired-end FASTQ（R1+R2）打包为单个 .grz（外层 paired 容器，内含两个子 .grz）
    #[arg(long)]
    paired: bool,
    #[arg(short, long)]
    output: Option<PathBuf>,
    #[arg(short, long)]
    force: bool,
    /// 覆盖格式检测：fastq | sam | bam | vcf
    #[arg(long)]
    format: Option<String>,
    /// VBlock 大小（MB）。0（默认）= 16MB（R6 策略：体积随块长单调改善、wall/RSS
    /// 仍在 genozip 带内，依据见 resolve_vblock_bytes）。极限比率+内存充裕可显式 --vblock-mb 32/64。
    #[arg(long, default_value_t = 0.0)]
    vblock_mb: f64,
    #[arg(long, default_value = "auto")]
    compressor: String,
    #[arg(long, default_value_t = 6)]
    level: u32,
    /// 并行线程数（0=自动）
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// 关闭文件级校验和
    #[arg(long)]
    no_checksum: bool,
    /// 不生成 .grz.md5 分发清单（默认生成：记录 .grz 与内容物的 md5）
    #[arg(long)]
    no_md5: bool,
    /// 参考基因组 FASTA（**外部参考**：BAM/SAM 启用 ART 差分、FASTQ 启用参考比对存位置；
    /// 解压/校验时需提供同一参考，或用 -R 内嵌）。等价 genozip 的 -e。
    #[arg(short = 'r', long = "reference")]
    reference: Option<PathBuf>,
    /// 参考基因组 FASTA（**内嵌打包**：参考 zstd 压缩后随 .grz 存储，解压无需参考，
    /// 便于分发；容器增大约参考的 zstd 体积）。等价 genozip 的 -E。
    #[arg(short = 'R', long = "embed-ref", conflicts_with = "reference")]
    embed_ref: Option<PathBuf>,
    /// 极限比率档（--best）：把 LZMA 等昂贵编码器纳入候选集（最慢、最吃内存，
    /// 列式数据比率最优；2026-12-15 前名 --max-ratio）。
    /// 默认关闭——仅用便宜编码器，速度/内存友好。实测对默认档增益：wgs −25.8% /
    /// orf −5.3% / mouse −3.0% / atac −2.7% / bam −2.5% / vcf −0.01%（压缩慢
    /// 2.3–3×、RSS +27~49%；见 docs/GRZ_TASK_PLAN.md best 档判定与 GRZ_PROMPT.md S2）。
    #[arg(long)]
    best: bool,
    /// 保留原 .gz 文件字节（仅 .gz 输入）：整个原始文件直接入容器，解压还原为
    /// **原文件本身（逐字节一致，文件 md5 不变）**。代价：比率明显下降
    /// （gz 字节流对通用压缩器近不可压，实测约 +131%）——默认列式路径比率更好，
    /// 但解压会重打包 .gz（文件 md5 变）。当上游流水线要校验**原 .gz 文件的
    /// md5** 时用此档（实测 genozip 对普通 .gz 无文件级同一能力）。与 -r/-R 不兼容。
    #[arg(long = "keep-original-gz", short = 'k', conflicts_with_all = ["reference", "embed_ref"])]
    keep_original_gz: bool,
}

#[derive(clap::Args)]
struct DecompressArgs {
    input: PathBuf,
    #[arg(short, long)]
    output: Option<PathBuf>,
    #[arg(short, long)]
    force: bool,
    /// 使用容器内记录的原始文件名作为默认输出名
    #[arg(long)]
    keep_name: bool,
    /// 参考基因组 FASTA（解压 ART 差分 BAM / 参考差分 FASTQ 时必需；内嵌容器则无需）
    #[arg(short = 'r', long = "reference")]
    reference: Option<PathBuf>,
    /// 输出为未压缩纯文本；默认输出 gzip 压缩（BAM 始终为 BGZF，此参数对其无效）
    #[arg(short = 'p', long = "plain-text")]
    plain_text: bool,
    /// 并行解压线程数（0=自动）：并行解码 VBlock + 并行 gzip member
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// 输出 gzip 的压缩级别（0-9，默认 6）；仅 gzip 输出模式生效
    #[arg(long, default_value_t = 6)]
    level: u32,
}

#[derive(clap::Args)]
struct VerifyArgs {
    input: PathBuf,
    /// 参考基因组 FASTA（校验参考差分编码的 BAM/FASTQ 时必需；内嵌容器则无需）
    #[arg(short = 'r', long = "reference")]
    reference: Option<PathBuf>,
}

#[derive(clap::Args)]
struct InfoArgs {
    input: PathBuf,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum InputKind {
    Plain,
    GzText,
    Bam,
    /// 原始字节流（--keep-original-gz 直通）：不解压 gzip，原样读入。
    Raw,
}

fn main() {
    let cli = Cli::parse();
    init_tracing(cli.verbose, cli.quiet);
    match run(&cli) {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            progress::eprintln_wrapped(&format!("grz: {e}"));
            let code = match e.downcast_ref::<GzError>() {
                Some(ge) => ge.exit_code(),
                None => exit::GENERAL_ERROR,
            };
            std::process::exit(code);
        }
    }
}

fn run(cli: &Cli) -> anyhow::Result<i32> {
    // 进度条仅在 -v（且未 -q）时启用；默认模式不产生任何额外输出。
    let show_progress = cli.verbose >= 1 && !cli.quiet;
    // 解压：把 rayon 全局池钉到 --threads。解压的三层嵌套并行（VBlock × section × 输出
    // 成员）若在默认全局池（= 逻辑核数，本机 128）上铺开会过订阅——空闲 worker 自旋 +
    // 压缩器工作区按线程复制：实测 big_mouse 解压 user 33.6s→40.2s、RSS 1.42GB→1.71GB。
    // 压缩侧刻意不钉：VBlock 编码并发已被有界窗口（COMPRESS_WINDOW_MAX）约束，钉池无收益；
    // 而 VCF/BAM 的输入解析按行/按记录并行、并行度越高越好，实测钉到 32 会让
    // vcf_1m 压缩 wall +8%、rep_bam +5%。
    if let Cmd::Decompress(a) = &cli.cmd {
        if a.threads > 0 {
            let _ = rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global();
        }
    }
    match &cli.cmd {
        Cmd::Compress(a) => cmd_compress(a, cli.quiet, show_progress).map(|_| exit::OK),
        Cmd::Decompress(a) => cmd_decompress(a, show_progress).map(|_| exit::OK),
        Cmd::Verify(a) => cmd_verify(a, cli.quiet, show_progress).map(|_| exit::OK),
        Cmd::Info(a) => cmd_info(a, show_progress).map(|_| exit::OK),
    }
}

fn init_tracing(verbose: u8, quiet: bool) {
    let level = if quiet {
        "error"
    } else {
        match verbose {
            0 => "warn",
            1 => "info",
            _ => "debug",
        }
    };
    let filter = std::env::var("RUST_LOG").unwrap_or_else(|_| level.to_string());
    tracing_subscriber::fmt().with_env_filter(filter).with_target(false).init();
}

// ------------------------- 输入/输出辅助 -------------------------

/// 进度条标签：输入文件名（stdin 用 "stdin"）。
fn input_label(path: &Path) -> String {
    if path.as_os_str() == "-" {
        "stdin".to_string()
    } else {
        path.file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| path.display().to_string())
    }
}

fn read_container(path: &Path, prog: &IoProgress) -> GzResult<Vec<u8>> {
    if path.as_os_str() == "-" {
        let mut buf = Vec::new();
        prog.wrap(stdin()).read_to_end(&mut buf).map_err(GzError::Io)?;
        Ok(buf)
    } else {
        let f = File::open(path).map_err(|e| {
            GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
        })?;
        let mut buf = Vec::new();
        prog.wrap(f).read_to_end(&mut buf).map_err(|e| {
            GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
        })?;
        Ok(buf)
    }
}

fn open_write(path: &Path, force: bool) -> GzResult<Box<dyn Write + Send>> {
    if path.as_os_str() == "-" {
        return Ok(Box::new(stdout()));
    }
    if path.exists() && !force {
        return Err(GzError::OutputExists(path.display().to_string()));
    }
    let f = File::create(path).map_err(|e| {
        GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
    })?;
    Ok(Box::new(BufWriter::with_capacity(1 << 20, f)))
}

/// 依据扩展名或 --format 选择解析器与输入解码方式。reference 存在时：
/// BAM/SAM 使用 ART 差分编解码器；FASTQ 使用参考比对存位置（FastqWithRef）。
/// keep_original_gz（--keep-original-gz）：.gz 输入走原始字节流直通（文件级 md5 同一），
/// 明文输入报错（本就字节同一、无需直通），其余格式暂不支持。
fn pick_format(
    path: &Path,
    explicit: Option<&str>,
    reference: Option<&Arc<Reference>>,
    keep_original_gz: bool,
) -> GzResult<(Box<dyn FormatCodec>, InputKind)> {
    let name = match explicit {
        Some(s) => s.to_ascii_lowercase(),
        None => {
            let p = path.to_string_lossy().to_ascii_lowercase();
            if p == "-" {
                return Err(GzError::UnsupportedFormat("stdin 需显式 --format 指定格式".into()));
            }
            let gz = p.ends_with(".gz");
            let base = if gz { &p[..p.len() - 3] } else { &p };
            if base.ends_with(".bam") {
                "bam"
            } else if base.ends_with(".fastq") || base.ends_with(".fq") {
                if gz {
                    "fastq.gz"
                } else {
                    "fastq"
                }
            } else if base.ends_with(".sam") {
                "sam"
            } else if base.ends_with(".vcf") {
                if gz {
                    "vcf.gz"
                } else {
                    "vcf"
                }
            } else {
                return Err(GzError::UnsupportedFormat(format!(
                    "无法从扩展名判断格式: {}（可用 --format 指定）",
                    path.display()
                )));
            }
            .to_string()
        }
    };
    match name.as_str() {
        "fastq.gz" | "fq.gz" | "vcf.gz" if keep_original_gz => {
            Ok((Box::new(genozip_rs::parse::raw::Raw), InputKind::Raw))
        }
        _ if keep_original_gz => Err(GzError::UnsupportedFormat(format!(
            "--keep-original-gz 仅支持 .gz 输入（明文输入解压本就字节级一致；BAM 暂不支持）: {name}"
        ))),
        "fastq" | "fq" => {
            let codec: Box<dyn FormatCodec> = match reference {
                Some(r) => {
                    Box::new(genozip_rs::parse::fastq::FastqWithRef::for_compress(r.clone())?)
                }
                None => Box::new(genozip_rs::parse::fastq::Fastq),
            };
            Ok((codec, InputKind::Plain))
        }
        "fastq.gz" | "fq.gz" => {
            let codec: Box<dyn FormatCodec> = match reference {
                Some(r) => {
                    Box::new(genozip_rs::parse::fastq::FastqWithRef::for_compress(r.clone())?)
                }
                None => Box::new(genozip_rs::parse::fastq::Fastq),
            };
            Ok((codec, InputKind::GzText))
        }
        "sam" => {
            let codec: Box<dyn FormatCodec> = match reference {
                Some(r) => Box::new(genozip_rs::parse::sam::SamWithRef::new(r.clone())),
                None => Box::new(genozip_rs::parse::sam::Sam),
            };
            Ok((codec, InputKind::Plain))
        }
        "bam" => {
            // 无外部参考 → 数据自建参考（self-ref）默认：= genozip REF_INTERNAL 的默认行为。
            // 实测重复率全区间赢（rep.bam 2.87 reads/pos 总 −5.4%；稀疏合成 1.00 reads/pos −5.6%），
            // 机制 = ASCII 模板 + LZMA 跨模板重叠 ≈ 隐式压实，对重复率不敏感，故无需模式选择。
            let codec: Box<dyn FormatCodec> = match reference {
                Some(r) => Box::new(bam::BamWithRef::new(r.clone())),
                None => Box::new(bam::BamSelfRef),
            };
            Ok((codec, InputKind::Bam))
        }
        "vcf" => Ok((Box::new(genozip_rs::parse::vcf::Vcf), InputKind::Plain)),
        "vcf.gz" => Ok((Box::new(genozip_rs::parse::vcf::Vcf), InputKind::GzText)),
        other => Err(GzError::UnsupportedFormat(format!("未知格式: {other}"))),
    }
}

/// 加载参考 FASTA（流式逐行解析：峰值内存 ≈ 参考本体，避免全量读入的 2× 峰值）。
fn load_reference(path: &Path) -> GzResult<Reference> {
    let file = std::fs::File::open(path).map_err(|e| {
        GzError::Io(std::io::Error::new(e.kind(), format!("参考 {}: {e}", path.display())))
    })?;
    Reference::from_fasta_read(std::io::BufReader::with_capacity(1 << 20, file))
}

fn open_input(
    path: &Path,
    kind: InputKind,
    prog: Option<&IoProgress>,
) -> GzResult<Box<dyn Read + Send>> {
    // Send 约束：GzText 的 PrefetchGzReader 把 raw 移入后台预取线程。File/Stdin 均 Send；
    // ProgressReader<R> = { inner: R, prog: IoProgress(Arc<Mutex<State>>) }，R: Send 即 Send。
    let raw: Box<dyn Read + Send> = if path.as_os_str() == "-" {
        Box::new(stdin())
    } else {
        Box::new(File::open(path).map_err(|e| {
            GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
        })?)
    };
    // 进度统计原始输入文件字节（在解码层之下），保证与文件总大小一致。
    let raw: Box<dyn Read + Send> = match prog {
        Some(p) => Box::new(p.wrap(raw)),
        None => raw,
    };
    Ok(match kind {
        InputKind::Plain | InputKind::Raw => raw,
        InputKind::GzText => Box::new(PrefetchGzReader::new(raw)),
        InputKind::Bam => Box::new(BgzfReader::new(raw)),
    })
}

// ------------------------- md5 分发清单 -------------------------
//
// 设计：`.grz.md5` 是标准 GNU md5sum 格式的附属清单（`<md5>  <文件名>`，text 模式两空格），
// 第一行为 .grz 本身（传输完整性），其后每行一个"内容物"（解压明文，等价 `zcat 原文件.gz | md5sum`）。
// 原则：**md5 锚定内容物而非 gzip 容器字节**——gzip 容器可由任何实现重建，
// 内容物才是数据的身份。接收方 `md5sum -c`（-p 解压）或 `zcat 解压输出 | md5sum` 即可对账。

/// 流式计算文件内容 md5。
fn md5_file(path: &Path) -> GzResult<[u8; 16]> {
    use md5::Digest;
    let mut f = File::open(path).map_err(|e| {
        GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", path.display())))
    })?;
    let mut h = md5::Md5::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf).map_err(GzError::Io)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finalize().into())
}

/// 原始文件名 → 解压明文名（去 .gz；与 `decompress -p` 的输出名一致）。
fn plain_content_name(name: &str) -> String {
    name.strip_suffix(".gz").map(|s| s.to_string()).unwrap_or_else(|| name.to_string())
}

/// `<主文件>.md5` 的路径。
fn sidecar_path(p: &Path) -> PathBuf {
    let mut s = p.as_os_str().to_os_string();
    s.push(".md5");
    PathBuf::from(s)
}

/// 写 .md5 清单（直接覆盖：它是主文件的附属衍生物，必须与刚写出的主文件同步）。
fn write_md5_sidecar(out_path: &Path, entries: Vec<(String, String)>) -> GzResult<()> {
    let mut text = String::new();
    for (md5, name) in &entries {
        text.push_str(&format!("{md5}  {name}\n"));
    }
    std::fs::write(sidecar_path(out_path), text).map_err(GzError::Io)
}

/// 解析清单中的"内容行"（文件名不以 `.grz` 结尾的行），返回 (md5hex, 文件名)。
fn parse_content_lines(text: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let mut it = line.splitn(2, char::is_whitespace);
        let Some(hex) = it.next() else { continue };
        let Some(name) = it.next() else { continue };
        let name = name.trim().trim_start_matches('*');
        if name.ends_with(".grz") {
            continue;
        }
        out.push((hex.to_ascii_lowercase(), name.to_string()));
    }
    out
}

/// 校验一条内容 md5；通过打印对账信息，不符返回 [`GzError::Md5Mismatch`]。
fn verify_one_md5(
    sidecar: &Path,
    expected_hex: &str,
    expected_name: &str,
    actual: &[u8; 16],
) -> GzResult<()> {
    let actual_hex = container::md5_hex(actual);
    if actual_hex == expected_hex {
        progress::eprintln_wrapped(&format!(
            "grz: 内容 md5 对账通过 [{expected_name}]: {actual_hex}"
        ));
        Ok(())
    } else {
        Err(GzError::Md5Mismatch {
            sidecar: sidecar.display().to_string(),
            expected: expected_hex.to_string(),
            actual: actual_hex,
        })
    }
}

/// 单流解压后自动对账：`<输入>.md5` 存在且含内容行才校验，否则静默跳过。
fn check_content_md5(input: &Path, stats: &Stats) -> GzResult<()> {
    let sp = sidecar_path(input);
    let Ok(text) = std::fs::read_to_string(&sp) else { return Ok(()) };
    let Some((hex, name)) = parse_content_lines(&text).into_iter().next() else { return Ok(()) };
    verify_one_md5(&sp, &hex, &name, &stats.content_md5)
}

/// paired 解压后自动对账：两行内容行按名字（plain 名）匹配，名字对不上则按顺序对应。
fn check_paired_md5(
    input: &Path,
    name1: &str,
    name2: &str,
    stats1: &Stats,
    stats2: &Stats,
) -> GzResult<()> {
    let sp = sidecar_path(input);
    let Ok(text) = std::fs::read_to_string(&sp) else { return Ok(()) };
    let lines = parse_content_lines(&text);
    if lines.len() < 2 {
        return Ok(());
    }
    let (p1, p2) = (plain_content_name(name1), plain_content_name(name2));
    let mut e1: Option<(String, String)> = None;
    let mut e2: Option<(String, String)> = None;
    for (hex, name) in &lines {
        if *name == p1 && e1.is_none() {
            e1 = Some((hex.clone(), name.clone()));
        } else if *name == p2 && e2.is_none() {
            e2 = Some((hex.clone(), name.clone()));
        }
    }
    let e1 = e1.unwrap_or_else(|| lines[0].clone());
    let e2 = e2.unwrap_or_else(|| lines[1].clone());
    verify_one_md5(&sp, &e1.0, &e1.1, &stats1.content_md5)?;
    verify_one_md5(&sp, &e2.0, &e2.1, &stats2.content_md5)
}

// ------------------------- 子命令 -------------------------

/// 大输入自动 probe-then-fix 阈值（输入磁盘字节）：大文件下首块串行
/// 探测成本被摊薄，净收益显著（BAM 实测 flush 时间 −70%、尺寸 +0.04%）。
const LARGE_INPUT_BYTES: u64 = 1 << 30; // 1 GiB

/// 解析 VBlock 字节数：`explicit_mb > 0` 时直接用；否则恒 16MB（R6 策略，2026-12-14）。
/// 依据（终态矩阵：6 数据集 × {4,8,16,32}MB，配合探测子段采样）：
/// - 体积随块长单调改善：vb16 = atac −17.6% / orf −3.9% / mouse −3.9% / wgs −4.2% /
///   vcf −4.4% / bam −2.8%；vb32 时 grz 5/6 数据集体积反超 genozip（唯 bam +9.3%）；
/// - wall/RSS：vb16 全数据集在 genozip ±15% 带内且 RSS 全低于 genozip；vb32 在
///   mouse 超带（flush 2.85s，块数 3 并行度坍塌）；
/// - 旧策略 disk/128 ∈ [4,16]MB 对基准规模文件全落 4MB 下限，上下文短于
///   genozip（vb≥16MB，32t ×1.5）4–6 倍——FASTQ/VCF 比率差的主因。
/// stdin（大小未知）同用 16MB。
fn resolve_vblock_bytes(explicit_mb: f64, _input_bytes: u64) -> usize {
    const DEFAULT: usize = 16 * 1024 * 1024;
    if explicit_mb > 0.0 {
        return (explicit_mb.max(0.001) * 1024.0 * 1024.0) as usize;
    }
    DEFAULT
}

fn file_size_or_zero(p: &std::path::Path) -> u64 {
    std::fs::metadata(p).map(|m| m.len()).unwrap_or(0)
}

fn cmd_compress(a: &CompressArgs, quiet: bool, show_progress: bool) -> anyhow::Result<()> {
    if a.paired {
        return cmd_compress_paired(a, quiet, show_progress).map_err(anyhow::Error::from);
    }
    // -R（内嵌打包）优先于 -r（外部参考）
    let (ref_path, embed) = match &a.embed_ref {
        Some(p) => (Some(p.clone()), true),
        None => (a.reference.clone(), false),
    };
    let reference = ref_path
        .as_ref()
        .map(|p| load_reference(p).map(Arc::new))
        .transpose()
        .map_err(anyhow::Error::from)?;
    let (fmt, kind) = pick_format(&a.input, a.format.as_deref(), reference.as_ref(), a.keep_original_gz)
        .map_err(anyhow::Error::from)?;
    let prog =
        IoProgress::for_input(&a.input, &format!("压缩 {}", input_label(&a.input)), show_progress);
    let reader = open_input(&a.input, kind, Some(&prog)).map_err(anyhow::Error::from)?;
    let mut br = BufReader::with_capacity(1 << 20, reader);

    let strategy = Strategy::parse(&a.compressor).map_err(anyhow::Error::from)?;
    let input_bytes = if a.input.as_os_str() == "-" {
        0
    } else {
        file_size_or_zero(&a.input)
    };
    // probe-then-fix（内部选择器模式；2026-12-15 撤销独立 --fast 用户旗标，判定见
    // docs/GRZ_TASK_PLAN.md）：首块探测 kind→胜者，后续块单路编码。
    // R2a：除 BAM 外全格式默认启用——fair 实测 FASTQ/VCF 首块胜者锁定的体积代价
    // +6B~+1,023B（≤0.016%），flush −50%、CPU −40~60%；BAM 有 +5.54% 体积代价
    // （首块胜者对异构块不泛化）且其 scan 仅占 wall ~5%，保持逐块全评估。
    // 大输入（>1 GiB）阈值保留：对 BAM 仍按规模强制启用（历史实测 flush 7s→2s）。
    // 用户面（2026-12-15 起）：非 BAM 与 >1GiB = probe 锁定（默认行为）；BAM ≤1GiB =
    // 逐块全评估。原 --fast 的有效面仅 BAM ≤1GiB（rep.bam 实测 CPU −45% / 体积
    // +6.2%，R2b P-gate 判边际不值），故撤旗标、机制保留。
    let fast = input_bytes > LARGE_INPUT_BYTES || kind != InputKind::Bam;
    if fast {
        eprintln!(
            "grz: 自动启用 probe-then-fix：速度 ~2-3×、尺寸近乎不变（BAM 保持逐块择优，除非大输入）"
        );
    }
    let opts = CompressOptions {
        vblock_bytes: resolve_vblock_bytes(a.vblock_mb, input_bytes),
        strategy,
        level: a.level,
        threads: a.threads,
        checksum: !a.no_checksum,
        reference: reference.clone(),
        embed_reference: embed,
        fast,
        best: a.best,
    };

    let out_path = match &a.output {
        Some(p) => p.clone(),
        None if a.input.as_os_str() == "-" => PathBuf::from("-"),
        None => {
            let mut s = a.input.clone().into_os_string();
            s.push(".grz");
            PathBuf::from(s)
        }
    };
    let orig_name =
        a.input.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();

    let mut writer = open_write(&out_path, a.force).map_err(anyhow::Error::from)?;
    let res = container::compress_stream(&mut br, &mut writer, fmt.as_ref(), &opts, &orig_name);
    prog.finish();
    let stats = res.map_err(anyhow::Error::from)?;
    writer.flush().map_err(anyhow::Error::from)?;

    // md5 分发清单：<out>.md5（GNU md5sum text 格式）。stdout / stdin 输入无法可靠命名时跳过。
    let mut sidecar_written = false;
    if !a.no_md5 && out_path.as_os_str() != "-" && !orig_name.is_empty() {
        let grz_md5 = md5_file(&out_path).map_err(anyhow::Error::from)?;
        let grz_name =
            out_path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let entries = vec![
            (container::md5_hex(&grz_md5), grz_name),
            // identity 模式（--keep-original-gz）：内容物 = 原文件字节本身（.gz 容器
            // 完整还原），名字保留原 .gz 名；默认列式路径内容为解压明文（剥 .gz）
            (
                container::md5_hex(&stats.content_md5),
                if a.keep_original_gz {
                    orig_name.clone()
                } else {
                    plain_content_name(&orig_name)
                },
            ),
        ];
        write_md5_sidecar(&out_path, entries).map_err(anyhow::Error::from)?;
        sidecar_written = true;
    }

    if !quiet {
        let ratio = if stats.compressed_size == 0 {
            0.0
        } else {
            stats.original_size as f64 / stats.compressed_size as f64
        };
        progress::eprintln_wrapped(&format!(
            "已压缩 {} -> {}  ({} -> {} 字节, {:.2}x, {} VBlock, {} 记录)",
            a.input.display(),
            out_path.display(),
            stats.original_size,
            stats.compressed_size,
            ratio,
            stats.vblocks,
            stats.record_count
        ));
        if sidecar_written {
            progress::eprintln_wrapped(&format!(
                "grz: md5 清单 -> {}（.grz 与内容物各一行，接收方 md5sum -c 可验）",
                sidecar_path(&out_path).display()
            ));
        }
    }
    Ok(())
}

/// 解压输出编码模式。
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum OutMode {
    /// 未压缩纯文本（仅 `-p/--plain-text`）。
    Plain,
    /// gzip 压缩（文本格式默认）。
    Gzip,
    /// BGZF（BAM 始终如此）。
    Bgzf,
    /// 原始字节流直通（FORMAT_RAW，--keep-original-gz 产物）：直写不包 gzip，
    /// 默认输出名用容器内原始名（还原 .gz 文件本体，文件级 md5 同一）。
    Raw,
}

/// 依据模式推导默认输出路径（未显式 `-o` 时）。
fn derive_out_path(input: &Path, orig_name: &str, keep_name: bool, mode: OutMode) -> PathBuf {
    // RAW 直通：输出即原文件字节，默认名恒用容器内原始名（含 .gz 后缀）
    let base = if (keep_name || mode == OutMode::Raw) && !orig_name.is_empty() {
        orig_name.to_string()
    } else {
        let s = input.to_string_lossy().to_string();
        s.strip_suffix(".grz").map(|x| x.to_string()).unwrap_or_else(|| format!("{s}.out"))
    };
    let named = match mode {
        OutMode::Gzip => {
            if base.ends_with(".gz") {
                base
            } else {
                format!("{base}.gz")
            }
        }
        OutMode::Plain => base.strip_suffix(".gz").map(|x| x.to_string()).unwrap_or(base),
        OutMode::Bgzf => {
            if base.ends_with(".bam") {
                base
            } else {
                format!("{base}.bam")
            }
        }
        OutMode::Raw => base,
    };
    PathBuf::from(named)
}

fn cmd_decompress(a: &DecompressArgs, show_progress: bool) -> anyhow::Result<()> {
    // stdin 或 --keep-name（需 footer 内原始名）→ 全量缓冲路径。
    if a.input.as_os_str() == "-" || a.keep_name {
        return cmd_decompress_buffered(a, show_progress);
    }
    let prog =
        IoProgress::for_input(&a.input, &format!("解压 {}", input_label(&a.input)), show_progress);
    // 文件输入：流式解压（峰值内存 ≈ threads×vblock，不再全量载入容器）。
    let mut f = File::open(&a.input).map_err(|e| {
        anyhow::Error::from(GzError::Io(std::io::Error::new(
            e.kind(),
            format!("{}: {e}", a.input.display()),
        )))
    })?;
    let mut m = [0u8; 5];
    let got = f.read(&mut m).map_err(anyhow::Error::from)?;
    f.seek(SeekFrom::Start(0)).map_err(anyhow::Error::from)?;
    if got == 5 && m == *container::PAIRED_MAGIC {
        let res = cmd_decompress_paired_stream(f, a, prog);
        return res.map_err(anyhow::Error::from);
    }
    let hdr = container::read_header(&mut f).map_err(anyhow::Error::from)?;
    f.seek(SeekFrom::Start(0)).map_err(anyhow::Error::from)?;
    // RAW 直通：输出名须用容器内原始名（.gz 还原），原始名在 footer——
    // 流式路径不解析 footer，回退全量缓冲路径（identity 场景文件规模可控）
    if hdr.format_id == container::FORMAT_RAW {
        return cmd_decompress_buffered(a, show_progress);
    }
    let is_bam = hdr.format_id == container::FORMAT_BAM;
    let mode = if is_bam {
        if a.plain_text {
            progress::eprintln_wrapped("grz: 提示：BAM 输出始终为 BGZF，--plain-text 对其无效");
        }
        OutMode::Bgzf
    } else if a.plain_text {
        OutMode::Plain
    } else {
        OutMode::Gzip
    };

    let out_path = match &a.output {
        Some(p) => p.clone(),
        None => derive_out_path(&a.input, "", false, mode),
    };
    let reference = a
        .reference
        .as_ref()
        .map(|p| load_reference(p).map(Arc::new))
        .transpose()
        .map_err(anyhow::Error::from)?;

    let mut file_writer = open_write(&out_path, a.force).map_err(anyhow::Error::from)?;
    let mut br = BufReader::with_capacity(1 << 20, prog.wrap(&mut f));
    let res = match mode {
        OutMode::Bgzf => {
            // R3b：BGZF 成员由各解码 worker 独立压缩（bgzf_members），主循环顺序
            // 拼接 + 流尾单 EOF——旧 BgzfWriter 串行 deflate 曾占 BAM 解压墙钟 ~90%。
            container::decompress_parallel(
                &mut br, &mut file_writer, reference, a.threads, a.level,
                container::OutFlavor::BgzfMember,
            )
        }
        OutMode::Gzip => {
            let mut w = file_writer;
            container::decompress_parallel(
                &mut br, &mut w, reference, a.threads, a.level,
                container::OutFlavor::GzipMember,
            )
        }
        OutMode::Plain => {
            let mut w = file_writer;
            container::decompress_parallel(
                &mut br, &mut w, reference, a.threads, a.level,
                container::OutFlavor::Plain,
            )
        }
        OutMode::Raw => {
            // 直通：解码字节即原文件字节，直写（不包 gzip）
            let mut w = file_writer;
            container::decompress_parallel(
                &mut br, &mut w, reference, a.threads, a.level,
                container::OutFlavor::Plain,
            )
        }
    };
    prog.finish();
    let stats = res.map_err(anyhow::Error::from)?;
    check_content_md5(&a.input, &stats).map_err(anyhow::Error::from)?;
    Ok(())
}

/// 全量缓冲解压（stdin / --keep-name 回退路径）。
fn cmd_decompress_buffered(a: &DecompressArgs, show_progress: bool) -> anyhow::Result<()> {
    let prog =
        IoProgress::for_input(&a.input, &format!("解压 {}", input_label(&a.input)), show_progress);
    let container = match read_container(&a.input, &prog) {
        Ok(c) => c,
        Err(e) => {
            prog.finish();
            return Err(anyhow::Error::from(e));
        }
    };
    if container.starts_with(container::PAIRED_MAGIC) {
        let res = cmd_decompress_paired(&container, a);
        prog.finish();
        return res.map_err(anyhow::Error::from);
    }
    let parsed = container::parse_container(&container).map_err(anyhow::Error::from)?;
    let is_bam = parsed.header.format_id == container::FORMAT_BAM;
    let is_raw = parsed.header.format_id == container::FORMAT_RAW;
    let mode = if is_raw {
        if a.plain_text {
            progress::eprintln_wrapped("grz: 提示：RAW 直通输出为原文件字节，--plain-text 对其无效");
        }
        OutMode::Raw
    } else if is_bam {
        if a.plain_text {
            progress::eprintln_wrapped("grz: 提示：BAM 输出始终为 BGZF，--plain-text 对其无效");
        }
        OutMode::Bgzf
    } else if a.plain_text {
        OutMode::Plain
    } else {
        OutMode::Gzip
    };
    let out_path = match &a.output {
        Some(p) => p.clone(),
        None if a.input.as_os_str() == "-" => PathBuf::from("-"),
        None => derive_out_path(&a.input, &parsed.orig_name, a.keep_name, mode),
    };
    let reference = a
        .reference
        .as_ref()
        .map(|p| load_reference(p).map(Arc::new))
        .transpose()
        .map_err(anyhow::Error::from)?;
    let mut file_writer = open_write(&out_path, a.force).map_err(anyhow::Error::from)?;
    let res = match mode {
        OutMode::Bgzf => {
            // R3b：同流式路径——BGZF 成员并行压缩，writer 直写拼接。
            container::decompress_parallel(
                &container[..], &mut file_writer, reference, a.threads, a.level,
                container::OutFlavor::BgzfMember,
            )
        }
        OutMode::Gzip => {
            let mut w = file_writer;
            container::decompress_parallel(
                &container[..], &mut w, reference, a.threads, a.level,
                container::OutFlavor::GzipMember,
            )
        }
        OutMode::Plain => {
            let mut w = file_writer;
            container::decompress_parallel(
                &container[..], &mut w, reference, a.threads, a.level,
                container::OutFlavor::Plain,
            )
        }
        OutMode::Raw => {
            // 直通：解码字节即原文件字节，直写（不包 gzip）
            let mut w = file_writer;
            container::decompress_parallel(
                &container[..], &mut w, reference, a.threads, a.level,
                container::OutFlavor::Plain,
            )
        }
    };
    prog.finish();
    let stats = res.map_err(anyhow::Error::from)?;
    check_content_md5(&a.input, &stats).map_err(anyhow::Error::from)?;
    Ok(())
}

/// paired 流式解压：读 paired 头部 → 用 take(len) 把两个子 .grz 分别喂给并行解压，不整体载入。
fn cmd_decompress_paired_stream(
    mut f: File,
    a: &DecompressArgs,
    prog: IoProgress,
) -> Result<(), GzError> {
    let (meta, len1, len2, meta_end) = {
        let mut br = BufReader::with_capacity(1 << 20, &mut f);
        let h = container::read_paired_header(&mut br)?;
        // 头部已消费；后续从当前文件位置继续读子容器。
        let pos = br.stream_position()?;
        drop(br);
        f.seek(SeekFrom::Start(pos))?;
        // 头部字节手动计入进度，保证 done 与文件总大小一致。
        prog.add(pos as usize);
        (h.0, h.1, h.2, pos)
    };
    let mode = if a.plain_text { OutMode::Plain } else { OutMode::Gzip };
    let gzip = mode == OutMode::Gzip;
    let (o1, o2) = match &a.output {
        Some(base) => {
            let b = base.to_string_lossy().to_string();
            let b = b.strip_suffix(".grz").map(|s| s.to_string()).unwrap_or(b);
            (
                PathBuf::from(out_name_for(&format!("{b}_1"), mode)),
                PathBuf::from(out_name_for(&format!("{b}_2"), mode)),
            )
        }
        None => (
            PathBuf::from(out_name_for(&meta.name1, mode)),
            PathBuf::from(out_name_for(&meta.name2, mode)),
        ),
    };
    // 双端子容器在文件中顺序排列。注意 `try_clone` 的句柄与原句柄**共享文件偏移**，
    // 交错读取会互相干扰，因此为第二条流重新打开一个独立句柄（流式路径仅文件输入）。
    let mut f2 = std::fs::File::open(&a.input).map_err(|e| {
        GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", a.input.display())))
    })?;
    f2.seek(SeekFrom::Start(meta_end + len1 as u64))?;
    let br = BufReader::with_capacity(1 << 20, prog.wrap(&mut f));
    let br2 = BufReader::with_capacity(1 << 20, prog.wrap(&mut f2));
    let mut w1 = open_write(&o1, a.force)?;
    let mut w2 = open_write(&o2, a.force)?;
    let r1 = br.take(len1 as u64);
    let r2 = br2.take(len2 as u64);
    let (stats1, stats2) = match container::decompress_paired_sync(
        r1, r2, &mut w1, &mut w2, gzip, a.level,
    ) {
        Ok(ss) => ss,
        Err(e) => {
            prog.finish();
            return Err(e);
        }
    };
    prog.finish();
    check_paired_md5(&a.input, &meta.name1, &meta.name2, &stats1, &stats2)?;
    progress::eprintln_wrapped(&format!(
        "grz: paired 流式解压 -> {} , {}",
        o1.display(),
        o2.display()
    ));
    Ok(())
}

fn cmd_verify(a: &VerifyArgs, quiet: bool, show_progress: bool) -> anyhow::Result<()> {
    let prog =
        IoProgress::for_input(&a.input, &format!("校验 {}", input_label(&a.input)), show_progress);
    let container = match read_container(&a.input, &prog) {
        Ok(c) => c,
        Err(e) => {
            prog.finish();
            return Err(anyhow::Error::from(e));
        }
    };
    let reference = a
        .reference
        .as_ref()
        .map(|p| load_reference(p).map(Arc::new))
        .transpose()
        .map_err(anyhow::Error::from)?;
    let res = container::verify_with(&container, reference);
    prog.finish();
    let r = res.map_err(anyhow::Error::from)?;
    if !quiet {
        progress::println_wrapped(&format!(
            "OK: {} 个 VBlock / {} 个 Section, 原始 {} 字节, {} 条记录 —— 全部校验通过",
            r.vblocks, r.sections, r.original_size, r.record_count
        ));
    }
    Ok(())
}

fn cmd_info(a: &InfoArgs, show_progress: bool) -> anyhow::Result<()> {
    let prog =
        IoProgress::for_input(&a.input, &format!("读取 {}", input_label(&a.input)), show_progress);
    let container = match read_container(&a.input, &prog) {
        Ok(c) => c,
        Err(e) => {
            prog.finish();
            return Err(anyhow::Error::from(e));
        }
    };
    prog.finish();
    let m = container::info(&container).map_err(anyhow::Error::from)?;
    println!("Type            : {}", m.format);
    println!("Original name   : {}", if m.orig_name.is_empty() { "-" } else { &m.orig_name });
    println!("Created by      : {}", m.created_by);
    println!("Codec version   : {}", m.codec_version);
    println!("VBlock size     : {} bytes", m.vblock_bytes);
    println!("VBlocks         : {}", m.vblocks);
    println!("Records         : {}", m.record_count);
    println!("Original size   : {}", m.original_size);
    println!("Compressed size : {}", m.compressed_size);
    println!("Factor          : {:.2}x", m.ratio);
    println!("File checksum   : {:016x}", m.file_checksum);
    if !m.section_breakdown.is_empty() {
        println!("\n全 VBlock 聚合 Section 尺寸 (kind / codec* / compressor* / recon合计 / comp合计；*codec取首现代表):");
        for (kind, codec, comp, recon, csize) in &m.section_breakdown {
            println!("  #{kind}  {codec:<8} {comp:<7} {recon:>10} -> {csize:>10}");
        }
    }
    Ok(())
}

// ------------------------- paired-end FASTQ -------------------------

/// 去掉 `.gz` 与 FASTQ 扩展名，得到用于配对判断的 core 名（mate 标记位于扩展名之前）。
fn core_name(s: &str) -> String {
    let mut t = s.trim_end_matches(".gz");
    for e in [".fastq", ".fq", ".fasta", ".fa"] {
        if let Some(x) = t.strip_suffix(e) {
            t = x;
            break;
        }
    }
    t.to_string()
}

/// 判断两个文件名是否符合常见 paired-end 命名约定（共享前缀 + _1/_2 或 _R1/_R2）。
fn is_paired_names(n1: &str, n2: &str) -> bool {
    let a = core_name(n1);
    let b = core_name(n2);
    for (x, y) in [("_1", "_2"), ("_R1", "_R2"), ("_r1", "_r2"), (".1", ".2")] {
        if let (Some(pa), Some(pb)) = (a.strip_suffix(x), b.strip_suffix(y)) {
            if pa == pb {
                return true;
            }
        }
    }
    false
}

/// 去掉 mate 标记得到公共前缀；无标记则回退 `<core>_paired`。
fn paired_base_name(n1: &str) -> String {
    let a = core_name(n1);
    for x in ["_1", "_2", "_R1", "_R2", "_r1", "_r2", ".1", ".2"] {
        if let Some(p) = a.strip_suffix(x) {
            return p.to_string();
        }
    }
    format!("{a}_paired")
}

fn cmd_compress_paired(a: &CompressArgs, quiet: bool, show_progress: bool) -> Result<(), GzError> {
    if a.reference.is_some() || a.embed_ref.is_some() {
        return Err(GzError::UnsupportedFormat(
            "--paired 暂不支持参考参数（-r/-R；单文件模式已支持 FASTQ 参考差分）".into(),
        ));
    }
    let r2 = a
        .input2
        .as_ref()
        .ok_or_else(|| GzError::UnsupportedFormat("--paired 需要第二个输入 (R2)".into()))?;
    let (fmt1, kind1) = pick_format(&a.input, a.format.as_deref(), None, false)?;
    if fmt1.format_id() != container::FORMAT_FASTQ {
        return Err(GzError::UnsupportedFormat("paired 目前仅支持 FASTQ".into()));
    }
    let (fmt2, kind2) = pick_format(r2, a.format.as_deref(), None, false)?;
    if fmt2.format_id() != container::FORMAT_FASTQ {
        return Err(GzError::UnsupportedFormat("paired 目前仅支持 FASTQ".into()));
    }
    let name1 = a.input.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    let name2 = r2.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    if !is_paired_names(&name1, &name2) {
        progress::eprintln_wrapped(&format!(
            "grz: 警告：文件名不符合 _1/_2 配对约定: {name1} / {name2}"
        ));
    }

    let strategy = Strategy::parse(&a.compressor)?;
    let input_bytes = file_size_or_zero(&a.input) + file_size_or_zero(r2);
    // R2a：paired 仅支持 FASTQ → probe-then-fix 默认启用（同单文件路径"非 BAM"规则）。
    let fast = true;
    eprintln!(
        "grz: 自动启用 probe-then-fix：速度 ~2-3×、尺寸近乎不变"
    );
    let opts = CompressOptions {
        vblock_bytes: resolve_vblock_bytes(a.vblock_mb, input_bytes),
        strategy,
        level: a.level,
        threads: a.threads,
        checksum: !a.no_checksum,
        reference: None,
        embed_reference: false,
        fast,
        best: a.best,
    };
    let out_path = match &a.output {
        Some(p) => p.clone(),
        None if a.input.as_os_str() == "-" => {
            return Err(GzError::UnsupportedFormat("paired 不支持 stdin".into()))
        }
        None => PathBuf::from(format!("{}.grz", paired_base_name(&name1))),
    };

    // 流式：不把明文读入内存；输出需可 seek（回填 len/crc），不支持 stdout。
    if out_path.exists() && !a.force {
        return Err(GzError::OutputExists(out_path.display().to_string()));
    }
    let f = File::create(&out_path).map_err(|e| {
        GzError::Io(std::io::Error::new(e.kind(), format!("{}: {e}", out_path.display())))
    })?;
    let prog = IoProgress::for_inputs(
        &[&a.input, r2],
        &format!("压缩 paired {}", input_label(&a.input)),
        show_progress,
    );
    let r1 = open_input(&a.input, kind1, Some(&prog))?;
    let r2r = open_input(r2, kind2, Some(&prog))?;
    let res = container::compress_paired_stream(r1, r2r, f, fmt1.as_ref(), &opts, &name1, &name2);
    prog.finish();
    let ps = res?;

    // md5 分发清单：.grz + R1 内容物 + R2 内容物（三行）。
    if !a.no_md5 {
        let grz_md5 = md5_file(&out_path)?;
        let grz_name =
            out_path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let entries = vec![
            (container::md5_hex(&grz_md5), grz_name),
            (container::md5_hex(&ps.r1.content_md5), plain_content_name(&name1)),
            (container::md5_hex(&ps.r2.content_md5), plain_content_name(&name2)),
        ];
        write_md5_sidecar(&out_path, entries)?;
    }

    if !quiet {
        let total_in = ps.r1.original_size + ps.r2.original_size;
        let total_out = ps.r1.compressed_size + ps.r2.compressed_size;
        let ratio = if total_out == 0 { 0.0 } else { total_in as f64 / total_out as f64 };
        progress::eprintln_wrapped(&format!(
            "已压缩 paired [{} + {}] -> {}  ({} -> {} 字节, {:.2}x, R1 {} 记录 / R2 {} 记录)",
            name1,
            name2,
            out_path.display(),
            total_in,
            total_out,
            ratio,
            ps.r1.record_count,
            ps.r2.record_count
        ));
    }
    Ok(())
}

fn cmd_decompress_paired(buf: &[u8], a: &DecompressArgs) -> Result<(), GzError> {
    let (meta, g1, g2) = container::decompress_paired(buf)?;
    let mode = if a.plain_text { OutMode::Plain } else { OutMode::Gzip };
    let gzip = mode == OutMode::Gzip;

    let (o1, o2) = match &a.output {
        Some(base) => {
            let b = base.to_string_lossy().to_string();
            let b = b.strip_suffix(".grz").map(|s| s.to_string()).unwrap_or(b);
            (
                PathBuf::from(out_name_for(&format!("{b}_1"), mode)),
                PathBuf::from(out_name_for(&format!("{b}_2"), mode)),
            )
        }
        None => (
            PathBuf::from(out_name_for(&meta.name1, mode)),
            PathBuf::from(out_name_for(&meta.name2, mode)),
        ),
    };

    let mut w1 = open_write(&o1, a.force)?;
    let mut w2 = open_write(&o2, a.force)?;
    let (stats1, stats2) = container::decompress_paired_sync(
        &g1[..], &g2[..], &mut w1, &mut w2, gzip, a.level,
    )?;
    if a.input.as_os_str() != "-" {
        check_paired_md5(&a.input, &meta.name1, &meta.name2, &stats1, &stats2)?;
    }
    progress::eprintln_wrapped(&format!("grz: paired 解压 -> {} , {}", o1.display(), o2.display()));
    Ok(())
}

fn out_name_for(name: &str, mode: OutMode) -> String {
    match mode {
        OutMode::Gzip => {
            if name.ends_with(".gz") {
                name.to_string()
            } else {
                format!("{name}.gz")
            }
        }
        OutMode::Plain => {
            name.strip_suffix(".gz").map(|s| s.to_string()).unwrap_or_else(|| name.to_string())
        }
        OutMode::Bgzf => name.to_string(),
        // paired 容器不会是 RAW 直通格式——防御分支：原名直用
        OutMode::Raw => name.to_string(),
    }
}
