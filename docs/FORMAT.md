# .grz 容器格式规范（genozip-rs，原创）

> 本格式为**自研**，仅借鉴 Genozip 的分层思想（分块 + 列式转置 + 专用编码 + 通用压缩 + 分块摘要 + 索引），
> **不与 Genozip 二进制兼容**（Genozip 为商业许可且专利待定）。所有多字节整数为**小端**。

## 1. 总体布局
```
HEADER | VBLOCK* | FOOTER
```

## 2. HEADER（固定，先写）
| 字段 | 类型 | 说明 |
|------|------|------|
| magic | char[4] | `GRNZ` |
| format_version | u16 | 容器格式版本（当前 3） |
| format_id | u8 | 1=FASTQ, 2=SAM, 3=BAM, 4=VCF, 5=RAW（`--keep-original-gz` 原字节直通） |
| flags | u16 | 保留（当前 0） |
| vblock_bytes | u32 | 每个 VBlock 目标未压缩字节数 |
| codec_version | u16 | 编码层版本（当前 1） |
| ref_present | u8 | 1=使用了参考（ART 差分），0=否 |
| ref_digest | u64 | 参考内容 `xxh3_64` 摘要（解压时校验，防止用错参考） |
| embed_ref | u8 | **v3**：1=参考已内嵌于容器（解压无需外部 `--reference`），0=否 |
| ref_comp_len | u64 | **v3**：内嵌参考 blob 字节数（`embed_ref=1` 时该 blob 紧随 header 之后、首个 VBlock 之前，为 zstd 压缩的 FASTA） |
| created_by_len | u16 | 创建者字符串长度 |
| created_by | char[] | 如 `genozip-rs 0.1.0` |
| header_crc32 | u32 | 覆盖以上所有头部字节 |

## 3. VBLOCK（0 个或多个，顺序写入）
| 字段 | 类型 | 说明 |
|------|------|------|
| vb_magic | char[4] | `VB01` |
| vblock_i | u32 | 块序号（0 基） |
| num_records | u32 | 该块记录数（文本按行计，含头部行；BAM 按对齐记录计） |
| digest | u64 | `xxh3_64` 覆盖该块各 Section 的**还原后**字节拼接（语义校验） |
| section_count | u16 | 该块 Section 数 |
| SECTION × section_count | | 见下 |

### SECTION
| 字段 | 类型 | 说明 |
|------|------|------|
| kind | u8 | 段类型（见各格式） |
| codec | u8 | 0=raw, 1=delta, 2=acgt2bit, 3=fqz（质量码本）, 4=monochar（字段级可逆变换） |
| compressor | u8 | 0=stored, 1=flate, 2=brotli, 3=lz4, 4=zstd, 5=lzma, 6=bzip2, 7=bsc（通用块压缩；**bsc=libbsc 上下文混合，含该段的 .grz 必须由启用 libbsc 的构建解压**，纯 Rust 构建只读 id 0–6） |
| recon_len | u32 | 变换前字节数（供 acgt2bit 还原尾部） |
| comp_len | u32 | 压缩后 payload 字节数 |
| crc32 | u32 | 覆盖压缩后的 payload（容器完整性） |
| payload | char[comp_len] | 压缩数据 |

## 4. FOOTER（最后写）
| 字段 | 类型 | 说明 |
|------|------|------|
| ft_magic | char[4] | `GFTR` |
| vblock_count | u32 | VBlock 数 |
| original_size | u64 | 逻辑流原始字节数（文本=文件字节；BAM=解压后原始 BAM 字节） |
| record_count | u64 | 记录总数 |
| file_checksum | u64 | `xxh3_64` 覆盖逻辑流原始字节（0 表示未启用校验） |
| checksum_algo | u8 | 1=xxh3, 0=none |
| orig_name_len | u16 | 原始文件名长度 |
| orig_name | char[] | 原始文件名（供 `--keep-name`） |
| INDEX × vblock_count | | 随机访问索引，见下 |
| footer_crc32 | u32 | 覆盖 `vblock_count .. INDEX 末尾`（不含 magic 与本字段） |

### INDEX 条目（随机访问）
| 字段 | 类型 |
|------|------|
| offset | u64（该 VBlock 在文件中的字节偏移） |
| comp_len | u64（该 VBlock 占用字节数） |
| num_records | u32 |
| digest | u64 |

## 5. 各格式 Section 类型
- **FASTQ**：`QNAME_LEN=1, QNAME=2, SEQ_LEN=3, SEQ=4, QUAL=5`。`QNAME`/`SEQ` 段带自描述首字节 flag：名字模板 0x01（定宽）/0x03（变宽 token）、paired mate 引用 0x02、参考模式 LITERAL/REF/SPLIT——与旧布局并存、按 flag 分派。
- **SAM**：`HEADER=30, QNAME=31, FLAG=32, RNAME=33, POS=34, MAPQ=35, CIGAR=36, RNEXT=37, PNEXT=38, TLEN=39, SEQ=40, QUAL=41, TAGS=42`
- **BAM**：`HEADER=50, READ_NAME=51, FLAG=52, REFID=53, POS=54, MAPQ=55, BIN=56, NEXT_REF=57, NEXT_POS=58, TLEN=59, CIGAR=60, SEQ=61, QUAL=62, TAGS=63, SEQ_PAD=64, SEQ_PACKED=65, READ_NAME_TMPL=66, SEQ_TMPL=67, NEXT_POS_MATE=68`
  - `REFID/POS` 采用 **gpos 差分**：`varint(count) ++ zigzag-varint(delta_i)*`（相邻坐标差很小）。
  - `NEXT_POS` 二选一（编码端 lzma-6 压后取小）：`NEXT_POS`(58) 同上列差分；`NEXT_POS_MATE`(68) 存 **mate offset** `varint(count) ++ zigzag-varint(npos_i − pos_i)*`，解码端用 POS 列重建（paired 数据 mate 位置与自身强相关，rep.bam 实测 220K→80K）。老文件只有 58，按段类型分派兼容。
  - `SEQ_PAD` 存每条记录 4-bit 打包末字节的低 4 位填充，保证**原始 BAM 字节级**还原。
  - **SEQ 存储三态**（解压端 `bam_reconstruct` 按段存在与否分派，无需 flag/参考）：
    - **数据自建参考（默认，无 `-r`）**：`SEQ_TMPL`(参考图：逐位点覆盖读**多数票共识**碱基，平票取小 nibble；ASCII 列式、首现序) + `SEQ`(per-record blob：`SR_LIT[0]` / `SR_MATCH[1]` / `SR_DELTA[2][varint nmis][(varint idx, base)*]`) + `SEQ_PACKED`(扁平流：unmapped + 长度不符序列，4bit)。解码端按 (flag,ref_id,pos) 首现次序重建参考索引。共识参考洗掉测序错误（first-wins 单读样本被错误污染；rep.bam 实测 blob 失配 525K→127K）。机制 = genozip REF_INTERNAL 同源（数据自建参考、无需外部基因组）。
    - **ART（`-r` 外部参考）**：`SEQ` = 差分 blob：`mode(1B)`；`mode=1`：`varint(l_seq), pad(1B), varint(nmis), (varint(idx), base)*`（只存与参考的错配/插入）；`mode=0`：`varint(l_seq), ascii, pad`（不可比对时回退）。解压需同一参考（头部存 `ref_present`+`ref_digest`）。
    - **旧文件**：`SEQ_PACKED`（4bit 全序列、无参考）或 `SEQ`（ASCII），按分派读。
  - `READ_NAME_TMPL`=66：读名变宽 token 模板编码（与旧 `READ_NAME`=51 pack_columns 并存，按存在与否分派）。
- **VCF**：`HEADER=10, CHROM=11, POS=12, ID=13, REF=14, ALT=15, QUAL=16, FILTER=17, INFO=18, FORMAT=19, SAMPLES=20, POS_DELTA=21`
  - `POS_DELTA`(21)：POS 数值差值编码 `varint(n) + zigzag(pos[0]) + zigzag(pos[i]−pos[i−1])*`，与文本 `POS`(12) 互斥、按存在与否分派（老文件照解）。十进制文本直存对连续/平滑坐标浪费大（bp_1m 实测 259,428 → 403）。非数值 POS（畸形行）/前导零回退文本列。

列式段采用自定界编码：`varint(count) ++ varint(len_i)* ++ 拼接数据`（见 `parse::pack_columns`）。
头部（HEADER 段）仅出现在首个 VBlock。

## 6. 校验机制（三级）
1. 每 Section 压缩 payload 的 CRC32（容器字节完整性）。
2. 每 VBlock 还原流的 xxh3 摘要（语义完整性，解压时重算比对）。
3. 整文件逻辑流的 xxh3（`file_checksum`，解压末尾比对）。

## 7. 版本与扩展
- `format_version` / `codec_version` 提供向前兼容判断。
- `flags`、`kind` 命名空间预留扩展位。
- 新增格式 = 实现 `FormatCodec`（`scan_vblock` + `to_sections` + `from_sections`）并在 `format_from_id` 注册。

## 8. paired-end FASTQ 容器（`GRNZP`，v0.1 扩展）
将 R1/R2 打包进**单个文件**：外层封装两个完整单流 `.grz` 子容器，零破坏复用全部三级校验，且与单流 `.grz` 向后兼容（magic 不同）。
```
GRNZP | ver u16 | n1len u16 | name1 | n2len u16 | name2 | len1 u64 | len2 u64 | crc32 | grz1 | grz2
```
- `crc32` 覆盖 `ver..len2`（元数据）；`grz1/grz2` 各自内部三级校验独立。
- 配对识别：`name1/name2` 记录原始名；CLI 校验共享前缀 + `_1/_2`、`_R1/_R2`、`.1/.2`（mate 标记位于扩展名之前），不符仅告警不阻断。
- 解压：检测 `GRNZP` → 拆两子容器 → 各自并行解压 → 输出两个文件（默认 gzip，`-p` 纯文本）。

## 9. SAM ART（参考差分扩展到 SAM）
- 与 BAM 一致：提供 `--reference` 时，`SEQ`（kind=40）段改为差分 blob：`mode(1B)`；`mode=1`：`varint(l_seq), varint(nmis), (varint(idx), base)*`；`mode=0`：`varint(l_seq), ascii`（未比对/无该 contig 回退字面）。
- SAM `POS` 为 1-based，映射参考 0-based；CIGAR `M/=/X` 取参考碱基，`I/S` 存哨兵，`D/N` 推进参考坐标。
- 默认参考**不内嵌**容器（仅存 `ref_present`+`ref_digest`），解压需同一参考（`NeedsReference` 错误，退出码 2），避免大参考导致容器膨胀。
- **v3 `--embed-reference`**：可选把参考 FASTA（经 zstd 压缩）内嵌进容器（`embed_ref=1` + `ref_comp_len` + blob，位于 header 之后、首个 VBlock 之前），解压时自动恢复、**无需外部 `--reference`**，实现自包含；代价是容器增大（约参考的 zstd 压缩体积）。reader 按 `format_version` 兼容 v2（无 embed 字段）。

## 10. 并行解压（`decompress_parallel`）
- 顺序读取 VBlock 压缩字节 → rayon **并行解码**（section crc32 + vblock xxh3 校验）→ 按序写出。
- `gzip` 输出模式：每个 VBlock 明文独立压成一个 gzip member，输出为 **multi-member gzip**（`gunzip`/`zcat`/`MultiGzDecoder` 可读），gzip 吞吐随线程近线性扩展。
- 末尾换行按 `original_size` 裁剪，输出明文与串行 `decompress_stream` **字节级一致**；三级校验语义不变。
- CLI：`gz decompress --threads N --level L`（`--level` 仅影响 gzip 输出）。
