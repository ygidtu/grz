# vendored: libbsc（Block Sorting Compressor）

本目录是 **[libbsc](http://libbsc.com/)** 的原样 vendored 拷贝，供 grz 的 `Compressor::Bsc`
（QUAL/TAGS 段的高熵上下文混合压缩）使用。

## 出处与许可

- **项目**：libbsc / bsc —— Block Sorting, Lossless Data Compression Library
- **作者**：Ilya Grebnov <ilya.grebnov@gmail.com>（完整贡献者见 `AUTHORS.libbsc`）
- **版本**：3.3.12（见 `libbsc.h` 的 `LIBBSC_VERSION_STRING`）
- **许可**：**Apache License 2.0**（全文见 `LICENSE.libbsc`）。与 grz 的 MIT 许可兼容。
- **上游**：http://libbsc.com/

本目录源码**未做任何修改**（逐字节来自 genozip 项目 `src/bsc/`，其本身也是 libbsc 的
vendored 拷贝）。集成只发生在 grz 自有代码里：`build.rs`（编译）与 `src/bsc.rs`（FFI）。

## grz 如何使用

只调用 libbsc 的 4 个 C API（`extern "C"`，见 `libbsc.h`）：

| 函数 | 用途 |
|---|---|
| `bsc_init` | 幂等初始化（`src/bsc.rs` 用 `OnceLock` 保证一次） |
| `bsc_compress` | 压缩一个内存块（BWT + QLFC adaptive） |
| `bsc_store` | 不可压时原样存储回退 |
| `bsc_block_info` / `bsc_decompress` | 解压（先取块大小再解） |

**未启用**的能力（保持精简与可移植）：CUDA（`cuda/*.cu` 不参与编译，仅 `.cuh` 声明被
无条件 include）、OpenMP 多线程、ST3–ST8 sort transform 之外的变体。

## 构建（见根目录 `build.rs`）

**可移植基线**编译：不加 `-march`、不预定义 `LIBBSC_CPU_FEATURE`、不开 OpenMP/CUDA。
libbsc 按架构自动落到基线指令集（x86-64 → SSE2，ARM64 → NEON），libsais 内部再做运行时
CPU 探测。**实测**（rn_sample QUAL 57 MB）：基线与 `-march=haswell`/AVX2 构建压缩率完全
一致、速度仅差约 2.5%，因此无需 genozip 那套不可移植的 `haswell` 固定指令集。

C++ 源（`*.cpp`）与 `libsais.c`（C）由两个 `cc::Build` 分别编译，避免 `-std=gnu++11`
传给 C 编译器。

## 文件清单

- `libbsc.{h,cpp}` —— 公共 C API 与实现入口
- `qlfc.cpp` / `qlfc_model.*` / `coder.cpp` / `rangecoder.h` —— 上下文模型 + 熵编码（核心）
- `bwt.cpp` / `libsais.{h,c}` —— Burrows–Wheeler 变换（libsais 后缀数组）
- `st.cpp` —— Sort Transform（ST3–ST8）
- `lzp.cpp` / `detectors.cpp` / `preprocessing.cpp` / `filters.h` —— LZP 与预处理
- `platform.{h,cpp}` / `adler32.*` —— 平台抽象、校验和
- `cuda/*.cuh` —— GPU 声明（不参与本构建）
- `LICENSE.libbsc` / `AUTHORS.libbsc` —— Apache-2.0 全文与贡献者