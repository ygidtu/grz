//! build.rs —— 编译 vendored libbsc（Apache-2.0 上下文混合压缩器）的 C/C++ 源码。
//!
//! 构建策略：**可移植基线**——不加 `-march`、不预定义 `LIBBSC_CPU_FEATURE`、不启用
//! OpenMP / CUDA。libbsc 按架构自动落到基线指令集（x86-64 → SSE2，ARM64 → NEON），
//! libsais 内部再做运行时 CPU 探测。实测（rn_sample QUAL 57MB）：基线与 AVX2 压缩率
//! 完全一致、速度仅差 ~2.5%，故无需 genozip 那套 `-march=haswell`（不可移植、老 CPU 会崩）。
//!
//! C++（qlfc/bwt/coder/…）与 libsais.c（C）分成两个 `cc::Build`：`-std=gnu++11` 是 C++
//! 标准，若混在一个 Build 里会把该 flag 传给 C 编译器导致 libsais 编译失败。
//! 链接顺序 bsc_cpp → bsc_sais：libbsc 引用 libsais 的符号，libsais 是叶子（不反向引用），
//! 左到右即可解析。

use std::env;
use std::path::PathBuf;

fn main() {
    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR"));
    let bsc_dir = manifest_dir.join("bsc");

    // vendored 源码在才编译；缺失则跳过（不阻断 crate 构建）。
    if !bsc_dir.join("libbsc.cpp").exists() {
        println!("cargo:warning=bsc/ 源码缺失，libbsc 不可用");
        return;
    }

    // 优化级别跟随 Cargo profile：release → -O3，dev/test → -O0（编得快）。
    let opt_level: u32 = env::var("OPT_LEVEL")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(3);
    let opt_flag = format!("-O{opt_level}");

    // ---- C++：bsc/ 下全部 .cpp ----
    let mut cpp = cc::Build::new();
    cpp.flag("-std=gnu++11")
        .flag(&opt_flag)
        .flag("-w") // vendored 第三方源码：抑制告警噪声
        .define("_GNU_SOURCE", None)
        .include(&bsc_dir);
    let entries = std::fs::read_dir(&bsc_dir).expect("读取 bsc/ 目录");
    let mut cpp_files: Vec<PathBuf> = entries
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().and_then(|e| e.to_str()) == Some("cpp"))
        .collect();
    cpp_files.sort(); // 确定性顺序
    for path in &cpp_files {
        cpp.file(path);
    }
    cpp.compile("bsc_cpp");

    // ---- C：libsais.c ----
    let mut c = cc::Build::new();
    c.flag(&opt_flag)
        .flag("-w")
        .define("_GNU_SOURCE", None)
        .include(&bsc_dir);
    c.file(bsc_dir.join("libsais.c"));
    c.compile("bsc_sais");

    // ---- 链接 ----
    let out_dir = env::var("OUT_DIR").expect("OUT_DIR");
    println!("cargo:rustc-link-search=native={out_dir}");
    println!("cargo:rustc-link-lib=static=bsc_cpp");
    println!("cargo:rustc-link-lib=static=bsc_sais");
    match env::var("CARGO_CFG_TARGET_OS").unwrap_or_default().as_str() {
        "macos" => println!("cargo:rustc-link-lib=c++"),
        "linux" | "android" => println!("cargo:rustc-link-lib=stdc++"),
        _ => {} // 其它平台（windows 等）暂不支持 C++ 运行时接线
    }

    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=bsc");
}