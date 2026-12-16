#!/usr/bin/env python3
# 测量：rep.bam mapped 读用"位置分组 + 共识模板 + 失配"编码的收益上限。
# 对照 genozip 的 SQBITMAP+SEQMIS 机制。不预设结论，只出原始计数 + 粗估字节。
import subprocess, collections

from pathlib import Path
BAM = str(Path(__file__).resolve().parents[2] / ".." / "genozip-official" / "bench" / "rep.bam")
p = subprocess.run(["samtools", "view", "-F", "4", BAM], capture_output=True, text=True)

groups = collections.defaultdict(list)   # (rname,pos) -> [seq,...]
for line in p.stdout.splitlines():
    f = line.split("\t")
    if len(f) < 10: continue
    groups[(f[2], f[3])].append(f[9])

total_reads = total_bases = 0
dup_reads = dup_bases = 0          # 与组内众数模板完全一致
near_reads = near_bases = mm_bases = 0   # 等长、仅失配
lit_reads = lit_bases = 0          # 长度不同->字面
ref_bases = 0                      # 各组众数模板之和（=自建参考体量）
gsizes = []
modes = []
for key, seqs in groups.items():
    gsizes.append(len(seqs))
    cnt = collections.Counter(seqs)
    mode, _ = cnt.most_common(1)[0]
    ref_bases += len(mode)
    for s in seqs:
        total_reads += 1; total_bases += len(s)
        if s == mode:
            dup_reads += 1; dup_bases += len(s)
        elif len(s) == len(mode):
            mm = sum(1 for a, b in zip(s, mode) if a != b)
            near_reads += 1; near_bases += len(s); mm_bases += mm
        else:
            lit_reads += 1; lit_bases += len(s)

    # 收集众数模板，供参考库压缩测量
    modes.append((key, mode))

# --- 参考库（各组众数，按基因组位置排序）2bit + LZMA 压缩 ---
import lzma
modes.sort(key=lambda km: (km[0][0], int(km[0][1])))
ref_seq = "".join(m for _, m in modes).encode()
# 2bit 打包
tbl = {ord('A'):0, ord('C'):1, ord('G'):2, ord('T'):3}
packed = bytearray(); acc = 0; nb = 0
for b in ref_seq:
    acc = (acc << 2) | tbl.get(b, 0); nb += 2
    if nb == 8: packed.append(acc); acc = 0; nb = 0
if nb: packed.append(acc << (8 - nb))
packed = bytes(packed)
ref_z = len(lzma.compress(packed, preset=9))
ref_z_ascii = len(lzma.compress(ref_seq, preset=9))
print(f"[参考库] 众数模板 {len(ref_seq)} bases ({len(modes)} 组) 2bit+LZMA = {ref_z/1e6:.3f}MB | ASCII+LZMA = {ref_z_ascii/1e6:.3f}MB | 对照 genozip SEC_REFERENCE=0.350MB")

gsizes.sort(reverse=True)
print("=== mapped 读按 (RNAME,POS) 分组 ===")
print(f"组数={len(groups)}  组大小 top5={gsizes[:5]}  中位数={gsizes[len(gsizes)//2]}")
print(f"mapped 总计: {total_reads} reads, {total_bases} bases")
print(f"  完全=模板(dup): {dup_reads} reads ({100*dup_reads/total_reads:.1f}%), {dup_bases} bases ({100*dup_bases/total_bases:.1f}%)")
print(f"  等长近重复   : {near_reads} reads ({100*near_reads/total_reads:.1f}%), 失配碱基 {mm_bases} ({100*mm_bases/max(near_bases,1):.2f}% of near bases)")
print(f"  字面(长度异) : {lit_reads} reads, {lit_bases} bases")
print(f"自建参考体量(各组众数之和): {ref_bases} bases")
print()
# 粗估编码字节（2bit 碱基；失配位置按 delta ~2B/个 粗估；dup 标志 ~1bit）
ref_bytes   = ref_bases * 2 / 8
dup_bytes   = dup_reads * 1 / 8
near_bytes  = mm_bases * 2 / 8 + near_reads * 2      # 失配碱基 2bit + 每条近重复的失配位置列表粗估 2B
lit_bytes   = lit_bases * 2 / 8
est = ref_bytes + dup_bytes + near_bytes + lit_bytes
print("=== 粗估'参考+失配'编码体量（2bit，未压；仅供量级判断）===")
print(f"  参考 {ref_bytes/1e6:.2f}MB + dup标志 {dup_bytes/1e6:.3f}MB + 近重复失配 {near_bytes/1e6:.2f}MB + 字面 {lit_bytes/1e6:.2f}MB")
print(f"  合计 ≈ {est/1e6:.2f} MB（未压缩；LZMA 后更小）")
print(f"  对照: grz SEQ_PACKED 全读 2.88MB; genozip mapped 段(SQBITMAP+SEQMIS+REF) ≈ 0.5MB")
print(f"  mapped 读全序列若 4bit+LZMA 直存 ≈ {total_bases*4/8/1e6:.2f}MB raw 上界")
