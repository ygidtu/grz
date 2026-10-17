//! 可选的 IO 进度条（`-v` 启用）。
//!
//! 设计约定：
//! - 默认（未传 `-v`）：不产生任何额外输出，现有行为完全不变。
//! - 传 `-v`：按输入文件总大小在 stderr 绘制单行进度条，实时显示
//!   已处理字节数 / 总字节数 / 百分比 / 传输速率 / 剩余时间（ETA），
//!   宽度自适应终端，刷新频率不超过 10 次/秒。
//! - 自动降级：输入文件小于 1MB、stderr 不是 TTY、或无法获取总大小（如 stdin）时，
//!   不显示进度条，仅在操作结束时输出一行最终统计。
//!
//! 进度通过 [`ProgressReader`] 包装输入 [`Read`] 实现：只统计从原始输入文件
//! 读出的字节数，与容器解码/压缩逻辑零耦合。

use std::io::{self, IsTerminal, Read, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// 显示进度条所需的最小输入文件总大小（1MB）。
pub const MIN_BAR_BYTES: u64 = 1 << 20;
/// 最大刷新频率（次/秒）。
pub const MAX_REFRESH_HZ: u64 = 10;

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
            let _ = err.write_all(b"\r\x1b[2K");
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
    let _ = err.write_all(b"\r");
    let _ = err.write_all(line.as_bytes());
    let _ = err.flush();
    s.last_draw = Some(now);
}

fn print_stats(s: &State, now: Instant) {
    let secs = (now - s.start).as_secs_f64();
    let avg = if secs > 0.0 { s.done as f64 / secs } else { 0.0 };
    let total = s.total.map(human_bytes).unwrap_or_else(|| "未知".to_string());
    eprintln!(
        "gz: {}: 已处理 {} / 总计 {}，用时 {:.1}s，平均 {}/s",
        s.label,
        human_bytes(s.done),
        total,
        secs,
        human_bytes(avg.max(0.0) as u64)
    );
}

/// 渲染一行进度条文本（纯函数，宽度自适应；便于测试）。
pub fn render_line(label: &str, done: u64, total: u64, rate: f64, width: usize) -> String {
    let pct = if total > 0 { (done as f64 * 100.0 / total as f64).min(100.0) } else { 0.0 };
    let eta = if total > 0 && done >= total {
        Duration::ZERO
    } else if total > 0 && rate > 0.0 {
        Duration::from_secs_f64((total - done) as f64 / rate)
    } else {
        Duration::ZERO
    };
    let tail = format!(
        "{pct:5.1}%  {}/{}  {}/s  ETA {}",
        human_bytes(done),
        human_bytes(total),
        human_bytes(rate.max(0.0) as u64),
        fmt_eta(eta)
    );
    let prefix = format!("{label}: ");
    let overhead = prefix.chars().count() + tail.chars().count() + 4; // "[..] "
    if width >= overhead + 8 {
        let bar_w = width - overhead;
        let filled = if total > 0 {
            ((bar_w as u128 * done as u128) / total as u128).min(bar_w as u128) as usize
        } else {
            0
        };
        let mut bar = String::with_capacity(bar_w);
        bar.push_str(&"=".repeat(filled));
        if filled < bar_w {
            bar.push('>');
            bar.push_str(&" ".repeat(bar_w - filled - 1));
        }
        format!("{prefix}[{bar}] {tail}")
    } else {
        // 终端过窄：放弃条形与速率/ETA，保留百分比与字节数，并截断标签。
        let short = format!("{pct:5.1}%  {}/{}", human_bytes(done), human_bytes(total));
        if width >= short.chars().count() + 2 {
            let budget = width - short.chars().count() - 1;
            let lab: String = label.chars().take(budget).collect();
            format!("{lab} {short}")
        } else {
            format!("{pct:5.1}%").chars().take(width).collect::<String>()
        }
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
fn term_width() -> usize {
    #[cfg(unix)]
    {
        let w = unsafe {
            let mut ws: libc::winsize = std::mem::zeroed();
            if libc::ioctl(libc::STDERR_FILENO, libc::TIOCGWINSZ, &mut ws) == 0 && ws.ws_col > 0 {
                ws.ws_col as usize
            } else {
                0
            }
        };
        if w > 0 {
            return w;
        }
    }
    std::env::var("COLUMNS")
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|&w| w > 0)
        .unwrap_or(80)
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
}
