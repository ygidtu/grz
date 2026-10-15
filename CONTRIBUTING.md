# 贡献指南

感谢你对 `genozip-rs` 的关注！本项目是教学/研究用的基因组数据压缩器，欢迎 issue 与 PR。

## 如何贡献

1. **提 issue**：报告 bug、提出功能建议或性能问题。请附上复现步骤、输入样本类型（FASTQ/SAM/BAM/VCF）、平台与 `gz` 版本。
2. **Fork + 分支**：从 `main` 新建分支，分支名建议 `<type>/<short-desc>`（如 `feat/paired-fastq`）。
3. **提交 PR**：描述改动动机与影响；关联相关 issue（`Closes #NN`）。

## 提交规范（Conventional Commits）

提交信息格式：`<type>: <description>`，常用 type：

- `feat`：新功能
- `fix`：缺陷修复
- `perf`：性能优化
- `refactor`：重构（不改外部行为）
- `docs`：文档
- `test`：测试
- `chore`：构建/工具/杂项
- `ci`：持续集成

示例：`feat: support paired-end FASTQ single-container packing`。

## 代码风格

- 统一使用 `rustfmt`（配置见 `rustfmt.toml`）。
- 通过 `clippy`（配置见 `clippy.toml`），CI 以 `-D warnings` 严格模式运行。
- 注释与文档字符串与代码语言保持一致（本项目文档以中文为主，标识符用英文）。

## 测试要求

任何改动都应保持或提升测试覆盖。提交前本地运行：

```bash
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test
cargo bench -- --quick   # 可选：性能基准
```

- 新增格式/编码路径需补：往返（字节级/语义级）、损坏检测、并行=串行一致性测试。
- 属性测试见 `tests/property.rs`。

## 许可

贡献即表示同意你的贡献在 MIT 许可证下发布（见 `LICENSE`）。

## 免责声明

本项目不复制 Genozip（Genozip Limited 商业许可）源码、不做字节兼容、不实现任何激活/许可证/网络校验，仅用于学习研究。
