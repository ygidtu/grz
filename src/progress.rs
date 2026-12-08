//! 可选的 IO 进度条（`-v` 启用）。
//!
//! 设计约定：
//! - 默认（未传 `-v`）：不产生任何额外输出，现有行为完全不变。
//! - 传 `-v`：按输入文件总大小在 stderr 绘制单行进度条，实时显示
//!   已处理字节数 / 总字节数 / 百分比 / 传输速率 / 剩余时间（ETA），
//!   宽度自适应终端（按**显示列数**计算，中文等全角字符记 2 列，保证整行不折行、
//!   用 `\r` + ESC[2K 原地刷新），刷新频率不超过 10 次/秒。
//! - 自动降级：输入文件小于 1MB、stderr 不是 TTY、或无法获取总大小（如 stdin）时，
//!   不显示进度条，仅在操作结束时输出一行最终统计。
//! - 终端宽度不够时按信息价值依次降级：先舍弃速率/ETA，再舍弃条形，始终保证整行不折行。
//! - 汇总/告警等人类可读消息用 [`eprintln_wrapped`] / [`println_wrapped`] 输出：
//!   TTY 下按显示列数折行（续行缩进），管道/重定向下保持单行，便于日志解析。
//!
//! 进度通过 [`ProgressReader`] 包装输入 [`Read`] 实现：只统计从原始输入文件
//! 读出的字节数，与容器解码/压缩逻辑零耦合。

use std::io::{self, IsTerminal, Read, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use unicode_width::{UnicodeWidthChar, UnicodeWidthStr};

/// ANSI：回到行首并清空整行（用于原地刷新，避免残留字符）。
const CLEAR_LINE: &[u8] = b"\r\x1b[2K";

/// 字符串在终端中占用的**显示列数**（CJK 全角字符占 2 列）。
/// 注意：不能用 `chars().count()` 做宽度预算，否则含中文的标签会让整行超出终端宽度，
/// 触发终端自动折行，导致每次刷新看起来“另起一行”。
fn cols(s: &str) -> usize {
    s.width()
}

/// 按显示列数截断字符串（不会把一个宽字符截成半列）。
fn truncate_cols(s: &str, budget: usize) -> String {
    let mut out = String::new();
    let mut used = 0usize;
    for c in s.chars() {
        let w = c.width().unwrap_or(0);
        if used + w > budget {
            break;
        }
        out.push(c);
        used += w;
    }
    out
}

/// 显示进度条所需的最小输入文件总大小（1MB）。
pub const MIN_BAR_BYTES: u64 = 1 << 20;
/// 最大刷新频率（次/秒）。
pub const MAX_REFRESH_HZ: u64 = 10;
/// 条形本身的最小可用显示列数（低于此值宁可去掉条形）。
const MIN_BAR_COLS: usize = 4;

fn refresh_interval() -> Duration {
    Duration::from_millis(1000 / MAX_REFRESH_HZ)
}

/// 判断是否应绘制进度条（纯决策逻辑，便于测试）。
pub fn bar_enabled(total: Option<u64>, is_tty: bool) -> bool {
    is_tty && matches!(total, Some(t) if t >= MIN_BAR_BYTES)
}

struct State {
    label: String,
    total: Option<u64>,
    done: u64,
    start: Instant,
    last_draw: Option<Instant>,
    last_done: u64,
    /// 平滑后的传输速率（字节/秒）。
    rate: f64,
    enabled: bool,
    show_bar: bool,
    finished: bool,
}

/// 共享的进度状态；可被多个 [`ProgressReader`] 引用（如 paired 两个输入）。
#[derive(Clone)]
pub struct IoProgress(Arc<Mutex<State>>);

impl IoProgress {
    /// 单输入：`path` 为 `"-"`（stdin）时总大小未知，自动降级。
    pub fn for_input(path: &Path, label: &str, enabled: bool) -> Self {
        Self::new(label, total_size(path), enabled)
    }

    /// 多输入（paired）：总大小为各输入文件大小之和；任一未知则整体未知。
    pub fn for_inputs(paths: &[&Path], label: &str, enabled: bool) -> Self {
        let sizes: Option<Vec<u64>> = paths.iter().map(|p| total_size(p)).collect();
        Self::new(label, sizes.map(|v| v.iter().sum()), enabled)
    }

    fn new(label: &str, total: Option<u64>, enabled: bool) -> Self {
        let show_bar = enabled && bar_enabled(total, io::stderr().is_terminal());
        IoProgress(Arc::new(Mutex::new(State {
            label: label.to_string(),
            total,
            done: 0,
            start: Instant::now(),
            last_draw: None,
            last_done: 0,
            rate: 0.0,
            enabled,
            show_bar,
            finished: false,
        })))
    }

    /// 用进度计数器包装一个输入 reader。
    pub fn wrap<R: Read>(&self, inner: R) -> ProgressReader<R> {
        ProgressReader { inner, prog: self.clone() }
    }

    /// 记录已处理字节并按节流规则刷新进度条。
    pub fn add(&self, n: usize) {
        let mut s = self.0.lock().unwrap();
        if !s.enabled {
            return;
        }
        s.done += n as u64;
        if !s.show_bar {
            return;
        }
        let now = Instant::now();
        if s.last_draw.map_or(true, |t| now - t >= refresh_interval()) {
            update_rate(&mut s, now);
            draw(&mut s, now);
        }
    }

    /// 结束进度：清除进度条行；降级模式下打印一行最终统计。幂等。
    pub fn finish(&self) {
        let mut s = self.0.lock().unwrap();
        if !s.enabled || s.finished {
            return;
        }
        s.finished = true;
        let now = Instant::now();
        if s.show_bar {
            update_rate(&mut s, now);
            draw(&mut s, now);
            let mut err = io::stderr();
            let _ = err.write_all(CLEAR_LINE);
            let _ = err.flush();
        } else {
            print_stats(&s, now);
        }
    }
}

fn update_rate(s: &mut State, now: Instant) {
    match s.last_draw {
        Some(t) => {
            let dt = (now - t).as_secs_f64();
            if dt > 0.0 {
                let inst = (s.done - s.last_done) as f64 / dt;
                s.rate = if s.rate > 0.0 { s.rate * 0.7 + inst * 0.3 } else { inst };
            }
        }
        None => {
            let dt = (now - s.start).as_secs_f64();
            if dt > 0.0 {
                s.rate = s.done as f64 / dt;
            }
        }
    }
    s.last_done = s.done;
}

fn draw(s: &mut State, now: Instant) {
    let line = render_line(&s.label, s.done, s.total.unwrap_or(0), s.rate, term_width());
    let mut err = io::stderr();
    // 先清行再写：短行覆盖长行时不会留下残字符；行宽已被限制在终端宽度内，不会折行。
    let _ = err.write_all(CLEAR_LINE);
    let _ = err.write_all(line.as_bytes());
    let _ = err.flush();
    s.last_draw = Some(now);
}

fn print_stats(s: &State, now: Instant) {
    let secs = (now - s.start).as_secs_f64();
    let avg = if secs > 0.0 { s.done as f64 / secs } else { 0.0 };
    let total = s.total.map(human_bytes).unwrap_or_else(|| "未知".to_string());
    eprintln_wrapped(&format!(
        "grz: {}: 已处理 {} / 总计 {}，用时 {:.1}s，平均 {}/s",
        s.label,
        human_bytes(s.done),
        total,
        secs,
        human_bytes(avg.max(0.0) as u64)
    ));
}

/// 渲染一行进度条文本（纯函数，宽度自适应；便于测试）。
/// 返回值的显示列数不超过 `width - 1`（留 1 列余量），从根上避免终端折行。
/// 空间不足时按信息价值依次降级：速率/ETA → 标签 → 条形，尽量保留 `[===]` 本体。
pub fn render_line(label: &str, done: u64, total: u64, rate: f64, width: usize) -> String {
    if width == 0 {
        return String::new();
    }
    let pct = if total > 0 { (done as f64 * 100.0 / total as f64).min(100.0) } else { 0.0 };
    let eta = if total > 0 && done >= total {
        Duration::ZERO
    } else if total > 0 && rate > 0.0 {
        Duration::from_secs_f64((total - done) as f64 / rate)
    } else {
        Duration::ZERO
    };
    let prefix = format!("{label}: ");
    // 用显示列数（不是字符数）做预算：中文标签每个字占 2 列。
    let bytes = format!("{pct:5.1}%  {}/{}", human_bytes_fixed(done), human_bytes_fixed(total));
    let tail =
        format!("{bytes}  {}/s  ETA {}", human_bytes_fixed(rate.max(0.0) as u64), fmt_eta(eta));
    let bar_overhead = cols(&prefix) + 4; // "[..] "

    // 1) 完整信息 + 条形
    if width >= bar_overhead + cols(&tail) + MIN_BAR_COLS {
        let bar_w = width - bar_overhead - cols(&tail);
        return fit(format!("{}{} {}", prefix, bar(done, total, bar_w), tail), width);
    }
    // 2) 丢掉速率与 ETA，保住条形
    if width >= bar_overhead + cols(&bytes) + MIN_BAR_COLS {
        let bar_w = width - bar_overhead - cols(&bytes);
        return fit(format!("{}{} {}", prefix, bar(done, total, bar_w), bytes), width);
    }
    // 3) 空间仍不够：保住百分比与字节数，按显示列数截断标签
    let bytes_cols = cols(&bytes);
    if width >= bytes_cols + 2 {
        let lab = truncate_cols(label, width - bytes_cols - 2);
        return fit(format!("{lab} {bytes}"), width);
    }
    // 4) 极窄：只剩百分比
    fit(format!("{pct:5.1}%"), width)
}

/// 生成宽度恰为 `bar_w` 显示列的进度条（含两侧方括号）。
fn bar(done: u64, total: u64, bar_w: usize) -> String {
    let filled = if total > 0 {
        ((bar_w as u128 * done as u128) / total as u128).min(bar_w as u128) as usize
    } else {
        0
    };
    let mut bar = String::with_capacity(bar_w + 2);
    bar.push('[');
    bar.push_str(&"=".repeat(filled));
    if filled < bar_w {
        bar.push('>');
        bar.push_str(&" ".repeat(bar_w - filled - 1));
    }
    bar.push(']');
    bar
}

/// 防御性裁剪：把整行限制在 `width - 1` 显示列内，宁可截断也不让终端自动折行。
fn fit(line: String, width: usize) -> String {
    let limit = width.saturating_sub(1);
    if cols(&line) <= limit {
        line
    } else {
        truncate_cols(&line, limit)
    }
}

/// 人类可读字节数（1024 进制）。
pub fn human_bytes(b: u64) -> String {
    const UNITS: [&str; 5] = ["B", "KiB", "MiB", "GiB", "TiB"];
    if b < 1024 {
        return format!("{b} B");
    }
    let mut v = b as f64;
    let mut u = 0usize;
    while v >= 1024.0 && u < UNITS.len() - 1 {
        v /= 1024.0;
        u += 1;
    }
    format!("{v:.1} {}", UNITS[u])
}

/// [`human_bytes`] 的定宽版（数值右对齐到 4 列），仅用于进度条：
/// 刷新时数值位数变化不会让整行左右抖动，也不会因 1 列之差把条形忽有忽无。
fn human_bytes_fixed(b: u64) -> String {
    const UNITS: [&str; 5] = ["B", "KiB", "MiB", "GiB", "TiB"];
    if b < 1024 {
        return format!("{b:>4} B");
    }
    let mut v = b as f64;
    let mut u = 0usize;
    while v >= 1024.0 && u < UNITS.len() - 1 {
        v /= 1024.0;
        u += 1;
    }
    format!("{v:>4.1} {}", UNITS[u])
}

/// 剩余时间格式化：`m:ss` 或 `h:mm:ss`。
pub fn fmt_eta(d: Duration) -> String {
    let s = d.as_secs();
    if s >= 3600 {
        format!("{}:{:02}:{:02}", s / 3600, (s % 3600) / 60, s % 60)
    } else {
        format!("{}:{:02}", s / 60, s % 60)
    }
}

fn total_size(path: &Path) -> Option<u64> {
    if path.as_os_str() == "-" {
        return None;
    }
    std::fs::metadata(path).ok().map(|m| m.len())
}

/// 终端宽度：优先 ioctl(TIOCGWINSZ)，其次 COLUMNS 环境变量，最后 80。
fn term_width_for(fd: i32) -> usize {
    #[cfg(unix)]
    {
        let w = unsafe {
            let mut ws: libc::winsize = std::mem::zeroed();
            if libc::ioctl(fd, libc::TIOCGWINSZ, &mut ws) == 0 && ws.ws_col > 0 {
                ws.ws_col as usize
            } else {
                0
            }
        };
        if w > 0 {
            return w;
        }
    }
    #[cfg(not(unix))]
    {
        let _ = fd;
    }
    std::env::var("COLUMNS")
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|&w| w > 0)
        .unwrap_or(80)
}

/// stderr 的终端宽度（进度条使用的流）。
fn term_width() -> usize {
    #[cfg(unix)]
    {
        term_width_for(libc::STDERR_FILENO)
    }
    #[cfg(not(unix))]
    {
        term_width_for(2)
    }
}

/// 在 `budget` 显示列内取出一段前缀，返回（已取, 剩余）；不会把宽字符切成半列。
fn split_cols(s: &str, budget: usize) -> (&str, &str) {
    let mut used = 0usize;
    let mut idx = 0usize;
    for (i, c) in s.char_indices() {
        let w = c.width().unwrap_or(0);
        if used + w > budget {
            break;
        }
        used += w;
        idx = i + c.len_utf8();
    }
    s.split_at(idx)
}

/// 按显示列数折行（优先在空白处断行），续行缩进 `indent` 个空格。
/// 用于人类可读的汇总/告警行：中文标签按字节宽度折行时容易错位，这里显式控制换行位置。
/// 纯函数，便于测试。
pub fn wrap_display(text: &str, width: usize, indent: usize) -> String {
    let text = text.trim_end();
    if width == 0 || text.is_empty() {
        return text.to_string();
    }
    let pad = " ".repeat(indent.min(width - 1));
    let mut lines: Vec<String> = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let limit =
            if lines.is_empty() { width } else { width.saturating_sub(pad.chars().count()) };
        let (head, tail) = split_cols(rest, limit.max(1));
        if tail.is_empty() {
            lines.push(rest.to_string());
            break;
        }
        // 优先在行内最后一个空白处断行；没有空白就在列边界硬断。
        let cut = match head.char_indices().rev().find(|(_, c)| c.is_whitespace()) {
            Some((i, _)) if i > 0 => i,
            _ => head.len(),
        };
        let (line, remainder) = rest.split_at(cut);
        lines.push(line.trim_end().to_string());
        rest = remainder.trim_start();
    }
    lines.join(&format!("\n{pad}"))
}

/// 向 stderr 输出一行人类可读信息：TTY 下按终端宽度折行，管道/重定向下保持单行（便于日志解析）。
pub fn eprintln_wrapped(text: &str) {
    if io::stderr().is_terminal() {
        eprintln!("{}", wrap_display(text, term_width().saturating_sub(1), 2));
    } else {
        eprintln!("{text}");
    }
}

/// 向 stdout 输出一行人类可读信息（规则同 [`eprintln_wrapped`]）。
pub fn println_wrapped(text: &str) {
    #[cfg(unix)]
    let width = term_width_for(libc::STDOUT_FILENO);
    #[cfg(not(unix))]
    let width = term_width_for(1);
    if io::stdout().is_terminal() {
        println!("{}", wrap_display(text, width.saturating_sub(1), 2));
    } else {
        println!("{text}");
    }
}

/// 计数型 reader 包装：透传读取并上报已处理字节数。
pub struct ProgressReader<R: Read> {
    inner: R,
    prog: IoProgress,
}

impl<R: Read> Read for ProgressReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n > 0 {
            self.prog.add(n);
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn bar_enabled_rules() {
        // 未知总大小 → 不显示
        assert!(!bar_enabled(None, true));
        // 小于 1MB → 不显示
        assert!(!bar_enabled(Some(MIN_BAR_BYTES - 1), true));
        assert!(!bar_enabled(Some(0), true));
        // 恰好 1MB 且 TTY → 显示
        assert!(bar_enabled(Some(MIN_BAR_BYTES), true));
        assert!(bar_enabled(Some(10 << 20), true));
        // 非 TTY → 不显示
        assert!(!bar_enabled(Some(10 << 20), false));
    }

    #[test]
    fn human_bytes_formats() {
        assert_eq!(human_bytes(0), "0 B");
        assert_eq!(human_bytes(999), "999 B");
        assert_eq!(human_bytes(1024), "1.0 KiB");
        assert_eq!(human_bytes(1 << 20), "1.0 MiB");
        assert_eq!(human_bytes(7867780), "7.5 MiB");
        assert_eq!(human_bytes(3u64 << 30), "3.0 GiB");
    }

    #[test]
    fn human_bytes_fixed_is_right_aligned() {
        assert_eq!(human_bytes_fixed(999), " 999 B");
        assert_eq!(human_bytes_fixed(5u64 << 20), " 5.0 MiB");
        assert_eq!(human_bytes_fixed(12_900_000), "12.3 MiB");
        assert_eq!(human_bytes_fixed(10u64 << 20).chars().count(), 8);
    }

    #[test]
    fn bar_layout_is_stable_across_frames() {
        // 同一任务的不同刷新帧：条形都在、整行宽度一致（数值位数变化不再让整行抖动）
        let label = "压缩 t_SRR123456_1.fastq";
        let total = 12_890_000u64;
        for width in [60usize, 80, 100] {
            let frames: Vec<String> = [1u64 << 20, 9 << 20, total]
                .iter()
                .map(|&done| render_line(label, done, total, 62_700_000.0, width))
                .collect();
            let w: Vec<usize> = frames.iter().map(|f| f.width()).collect();
            assert_eq!(w[0], w[1], "frames={frames:?}");
            assert!(w.iter().all(|&x| x < width), "frames={frames:?}");
            assert!(frames.iter().all(|f| f.contains('[') && f.contains(']')), "width={width}");
        }
    }

    #[test]
    fn fmt_eta_formats() {
        assert_eq!(fmt_eta(Duration::from_secs(0)), "0:00");
        assert_eq!(fmt_eta(Duration::from_secs(65)), "1:05");
        assert_eq!(fmt_eta(Duration::from_secs(3661)), "1:01:01");
    }

    #[test]
    fn render_line_fits_width() {
        let total = 10u64 << 20;
        for width in [80usize, 120, 60, 40] {
            let line = render_line("压缩 big.fastq", 5 << 20, total, 1_048_576.0, width);
            assert!(
                line.chars().count() <= width,
                "width={width} line={} chars={}",
                line,
                line.chars().count()
            );
            assert!(line.contains("5.0 MiB/10.0 MiB"));
            assert!(line.contains("50.0%"));
        }
        // 极窄终端：降级为纯数值行，仍不超过宽度
        let line = render_line("压缩 x", 1 << 20, 10 << 20, 1_048_576.0, 30);
        assert!(line.chars().count() <= 30);
        assert!(!line.contains('['));
        assert!(line.contains("10.0%"));
    }

    #[test]
    fn render_line_complete_shows_full_bar() {
        let line = render_line("解压 a.grz", 2000, 2000, 1000.0, 100);
        assert!(line.contains("100.0%"));
        assert!(line.contains("ETA 0:00"));
        assert!(line.contains("[=") && line.contains("=]"));
        assert!(!line.contains('>'));
    }

    #[test]
    fn progress_reader_counts_bytes() {
        // 测试环境 stderr 非 TTY → 自动降级（不绘制），但计数仍生效。
        let data = vec![7u8; 4096];
        let prog = IoProgress::new("test", Some(4096), true);
        assert!(!prog.0.lock().unwrap().show_bar);
        let mut r = prog.wrap(Cursor::new(data));
        let mut buf = [0u8; 1000];
        let mut total = 0usize;
        loop {
            let n = r.read(&mut buf).unwrap();
            if n == 0 {
                break;
            }
            total += n;
        }
        assert_eq!(total, 4096);
        assert_eq!(prog.0.lock().unwrap().done, 4096);
    }

    #[test]
    fn disabled_progress_is_noop() {
        let prog = IoProgress::new("test", Some(1 << 20), false);
        prog.add(100);
        let s = prog.0.lock().unwrap();
        assert!(!s.enabled);
        assert!(!s.show_bar);
    }

    #[test]
    fn total_size_stdin_unknown() {
        assert_eq!(total_size(Path::new("-")), None);
    }

    #[test]
    fn display_width_counts_cjk_as_two() {
        assert_eq!(cols("abc"), 3);
        assert_eq!(cols("压缩"), 4);
        assert_eq!(cols("压缩 a.fastq"), 4 + 1 + 7);
        // 截断按列进行，不会把一个宽字符切成半列
        assert_eq!(truncate_cols("压缩 abc", 6), "压缩 a");
        assert_eq!(truncate_cols("压缩 abc", 4), "压缩");
    }

    #[test]
    fn cjk_label_line_never_exceeds_terminal_width() {
        // 这是“每次刷新另起一行”的根因：含中文标签的行宽被低估 → 终端自动折行。
        let label = "压缩 SRR23937307_1_R1.fastq.gz";
        for width in [200usize, 120, 100, 80, 60, 45, 30, 20, 10, 3, 1] {
            let line = render_line(label, 1234 << 20, 9999 << 20, 5000.0, width);
            assert!(
                line.width() <= width.saturating_sub(1),
                "width={width} display={} line={line:?}",
                line.width()
            );
        }
    }

    #[test]
    fn full_bar_still_used_with_cjk_label() {
        // 足够宽时仍走带方括号的进度条分支，且行宽不超终端
        let line = render_line("解压 a.grz", 5 << 20, 10 << 20, 2_097_152.0, 100);
        assert!(line.contains('[') && line.contains(']'));
        assert!(line.width() < 100);
    }

    #[test]
    fn bar_survives_narrow_terminal_by_dropping_rate_and_eta() {
        let label = "压缩 t_SRR123456_1.fastq";
        let total = 12_890_000u64;
        // 80 列 + 长文件名：旧实现会丢掉整个条形；新实现先舍弃速率与 ETA，保住 `[===]`
        let line = render_line(label, 9 << 20, total, 62_700_000.0, 80);
        assert!(line.contains('[') && line.contains(']'), "line={line:?}");
        assert!(line.contains("73.2%"), "line={line:?}");
        assert!(!line.contains("ETA"), "速率/ETA 应被优先丢弃: {line:?}");
        assert!(line.width() <= 79, "display={}", line.width());
        // 各级降级都不超过终端宽度
        for width in (10..200usize).step_by(7) {
            let l = render_line(label, 9 << 20, total, 62_700_000.0, width);
            assert!(l.width() < width, "width={width} display={} line={l:?}", l.width());
        }
    }

    #[test]
    fn wrap_display_keeps_lines_within_width() {
        let text = "已压缩 t_SRR123456_1.fastq -> out.grz  (13488890 -> 5948296 字节, 2.27x, 206 VBlock, 60000 记录)";
        let words: Vec<&str> = text.split_whitespace().collect();
        for width in [80usize, 60, 40] {
            let wrapped = wrap_display(text, width, 2);
            let lines: Vec<&str> = wrapped.split('\n').collect();
            assert!(lines.len() > 1, "width={width} 应折行");
            for l in &lines {
                assert!(l.width() <= width, "width={width} line_width={} {l:?}", l.width());
            }
            // 折行只改变排版，不丢内容
            let got: Vec<&str> = wrapped.split_whitespace().collect();
            assert_eq!(got, words, "width={width} wrapped={wrapped:?}");
        }
        // 不需要折行时保持原样
        assert_eq!(wrap_display("短消息", 80, 2), "短消息");
        assert_eq!(wrap_display(text, 120, 2), text);
        // 宽度参数必须留 1 列余量：恰好等于显示宽度时会触发终端自动折行
        let need = text.width();
        assert_eq!(wrap_display(text, need, 2).split('\n').count(), 1);
        assert!(wrap_display(text, need - 1, 2).split('\n').count() > 1);
        // 极端窄宽度：不死循环、不把宽字符拆成半列
        let tiny = wrap_display("压缩 中文文件名中文文件名", 5, 2);
        for l in tiny.split('\n') {
            assert!(l.width() <= 4, "{l:?}");
        }
        assert_eq!(wrap_display("", 40, 2), "");
    }

    #[test]
    fn wrap_display_splits_at_spaces_not_mid_word() {
        let text = "alpha bravo charlie delta echo";
        let wrapped = wrap_display(text, 12, 2);
        let lines: Vec<&str> = wrapped.split('\n').collect();
        assert_eq!(lines, ["alpha bravo", "  charlie", "  delta echo"]);
        // 没有空白可断时按列边界硬断
        let hard = wrap_display("abcdefghij", 4, 0);
        assert_eq!(hard.split('\n').collect::<Vec<_>>(), ["abcd", "efgh", "ij"]);
    }

    #[test]
    fn overlong_cjk_label_truncated_in_narrow_terminal() {
        let line = render_line("压缩 一个非常长的中文文件名..fastq.gz", 1 << 20, 8 << 20, 1e6, 40);
        assert!(line.width() <= 39);
        assert!(line.contains("12.5%"));
    }
}
