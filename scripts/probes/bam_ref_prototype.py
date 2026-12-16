#!/usr/bin/env python3
# grz BAM "数据自建参考+失配" SEQ 编码 —— 无损原型 + 实测体量。
# 验证两件事：(1) 全部读 SEQ 逐字节无损重建；(2) 模板库+token 流的真实 LZMA 体量 vs grz SEQ_PACKED 2.88MB。
# 模型：mapped 读按 (RNAME,POS) 分组，组内众数=模板；读→ MATCH / DELTA(失配表) / LIT(字面)。
#       POS/RNAME 本就在 BAM（单独存），故 token 流不重复编码位置——等价于 grz 的 SEQ 列编码。
import subprocess, collections, lzma, sys, time

from pathlib import Path
BAM = str(Path(__file__).resolve().parents[2] / ".." / "genozip-official" / "bench" / "rep.bam")
GRZ_SEQ_PACKED = 2_876_244      # grz 现状 SEQ 列（4bit+xz2lzma，全 45.78M 碱基）
GENOZIP_SEQ_TOTAL = 2_000_000   # genozip 序列总成本量级（NONREF 1.48M + mapped ~0.5M）

t0 = time.time()
p = subprocess.run(["samtools", "view", BAM], capture_output=True, text=True)
reads = []
for line in p.stdout.splitlines():
    f = line.split("\t")
    if len(f) < 10: continue
    reads.append((int(f[1]), f[2], f[3], f[9]))   # flag, rname, pos, seq
print(f"[{time.time()-t0:.0f}s] 读入 {len(reads)} 条")

# 分组建模板（仅 mapped）
groups = collections.defaultdict(list)
for flag, rname, pos, seq in reads:
    if not (flag & 4):
        groups[(rname, pos)].append(seq)
template = {k: collections.Counter(v).most_common(1)[0][0] for k, v in groups.items()}

# 模板库（按染色体+位置排序，利于压缩）
def chrom_key(k):
    r, pos = k
    import re
    m = re.match(r"chr(\d+|M|X|Y)", r)
    order = {"M":23,"X":24,"Y":25}.get(m.group(1), int(m.group(1)) if m and m.group(1).isdigit() else 99)
    return (order, int(pos) if pos.lstrip("-").isdigit() else 0)
tpl_keys = sorted(template.keys(), key=chrom_key)
tpl_lib = "".join(template[k] for k in tpl_keys).encode()

# token 流编码
MATCH, DELTA, LIT = 0, 1, 2
tokens = bytearray()
n_match = n_delta = n_lit = 0
mm_total = 0
lit_bases = 0
for flag, rname, pos, seq in reads:
    T = None if (flag & 4) else template.get((rname, pos))
    if T is None:
        tokens.append(LIT); tokens += len(seq).to_bytes(4, "little"); tokens += seq.encode()
        n_lit += 1; lit_bases += len(seq)
    elif seq == T:
        tokens.append(MATCH); n_match += 1
    elif len(seq) == len(T) and len(seq) <= 255:
        mm = [(i, seq[i]) for i in range(len(seq)) if seq[i] != T[i]]
        tokens.append(DELTA); tokens += len(mm).to_bytes(2, "little")
        for i, b in mm:
            tokens.append(i); tokens.append(ord(b))
        n_delta += 1; mm_total += len(mm)
    else:
        tokens.append(LIT); tokens += len(seq).to_bytes(4, "little"); tokens += seq.encode()
        n_lit += 1; lit_bases += len(seq)

# ===== 无损重建验证 =====
tpl_map = template   # (rname,pos)->模板；解码端从模板库+位置重建，这里直接用同字典
recon = []
ti = 0
n = len(tokens)
for flag, rname, pos, seq in reads:
    t = tokens[ti]; ti += 1
    if t == MATCH:
        r = tpl_map[(rname, pos)]
    elif t == DELTA:
        cnt = int.from_bytes(tokens[ti:ti+2], "little"); ti += 2
        base = list(tpl_map[(rname, pos)])
        for _ in range(cnt):
            i = tokens[ti]; ti += 1
            b = chr(tokens[ti]); ti += 1
            base[i] = b
        r = "".join(base)
    else:
        ln = int.from_bytes(tokens[ti:ti+4], "little"); ti += 4
        r = tokens[ti:ti+ln].decode(); ti += ln
    recon.append(r)
    if r != seq:
        print(f"!! 重建不一致 @read {len(recon)-1}: 期望 {seq[:30]} 得到 {r[:30]}"); sys.exit(1)
assert ti == n, f"token 流未读完 {ti}/{n}"
print(f"[{time.time()-t0:.0f}s] 无损重建验证：{len(recon)} 条全部逐字节一致 ✓")

# ===== 实测体量 =====
tpl_z = len(lzma.compress(tpl_lib, preset=9))
tok_z = len(lzma.compress(bytes(tokens), preset=9))
total = tpl_z + tok_z
print()
print("=== 编码构成 ===")
print(f"  MATCH(=模板) {n_match} 条 | DELTA(失配表) {n_delta} 条/失配碱基 {mm_total} | LIT(字面) {n_lit} 条/{lit_bases} 碱基")
print(f"  模板库 {len(tpl_lib)} B -> LZMA {tpl_z} B")
print(f"  token 流 {len(tokens)} B -> LZMA {tok_z} B")
print()
print("=== SEQ 列总体量对比（全 45.78M 碱基）===")
print(f"  本原型(模板库+token)      = {total} B  ({total*8/45775596:.3f} b/bp)")
print(f"  grz 现状 SEQ_PACKED       = {GRZ_SEQ_PACKED} B  ({GRZ_SEQ_PACKED*8/45775596:.3f} b/bp)")
print(f"  genozip 序列总成本(量级)  ≈ {GENOZIP_SEQ_TOTAL} B")
print(f"  -> 本原型 vs grz: {100*(total-GRZ_SEQ_PACKED)/GRZ_SEQ_PACKED:+.1f}%  | vs genozip: {100*(total-GENOZIP_SEQ_TOTAL)/GENOZIP_SEQ_TOTAL:+.1f}%")
print(f"  注：token 流用朴素字节序列化(失配 3B/个)，未做熵编码；真实实现只会更小（此乃保守下界）。")
