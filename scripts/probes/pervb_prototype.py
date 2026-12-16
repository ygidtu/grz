#!/usr/bin/env python3
# 架构取舍测量：全局模板库 vs 逐 VBlock 模板（保持 grz 流式）。
# 注意：genozip 实为单遍 first-read-as-reference（源码 sam_seq.c:612 ref_set_nucleotide 用读自身序列填参考），非两遍；
# 本探针的“众数模板”是两遍设计选择——对 rep.bam 的精确重复，首读≈众数，两者几乎等价。
# 对坐标排序 BAM，同一位置的重复读相邻→大概率同 VBlock→逐块模板应≈全局。
# 方法：把读按文件序切成 N 个连续块（模拟 N 个 VBlock），每块独立建模板+编码+无损验证+LZMA，求和。
import subprocess, collections, lzma, sys, time, re

from pathlib import Path
BAM = str(Path(__file__).resolve().parents[2] / ".." / "genozip-official" / "bench" / "rep.bam")
GLOBAL_TOTAL = 2_375_072   # 上一轮全局模板原型实测

t0 = time.time()
p = subprocess.run(["samtools", "view", BAM], capture_output=True, text=True)
reads = []
for line in p.stdout.splitlines():
    f = line.split("\t")
    if len(f) < 10: continue
    reads.append((int(f[1]), f[2], f[3], f[9]))
print(f"[{time.time()-t0:.0f}s] {len(reads)} 条")

def chrom_key(k):
    r, pos = k
    m = re.match(r"chr(\d+|M|X|Y)", r)
    if not m: return (99, 0)
    g = m.group(1)
    order = {"M":23,"X":24,"Y":25}.get(g, int(g) if g.isdigit() else 99)
    return (order, int(pos) if pos.lstrip("-").isdigit() else 0)

MATCH, DELTA, LIT = 0, 1, 2

def encode_chunk(chunk):
    """对一块读建模板+编码，返回 (模板库bytes, token流bytes, 是否无损)."""
    groups = collections.defaultdict(list)
    for flag, rname, pos, seq in chunk:
        if not (flag & 4):
            groups[(rname, pos)].append(seq)
    tpl = {k: collections.Counter(v).most_common(1)[0][0] for k, v in groups.items()}
    keys = sorted(tpl.keys(), key=chrom_key)
    tpl_lib = "".join(tpl[k] for k in keys).encode()
    tokens = bytearray()
    for flag, rname, pos, seq in chunk:
        T = None if (flag & 4) else tpl.get((rname, pos))
        if T is None:
            tokens.append(LIT); tokens += len(seq).to_bytes(4,"little"); tokens += seq.encode()
        elif seq == T:
            tokens.append(MATCH)
        elif len(seq) == len(T) and len(seq) <= 255:
            mm = [(i, seq[i]) for i in range(len(seq)) if seq[i] != T[i]]
            tokens.append(DELTA); tokens += len(mm).to_bytes(2,"little")
            for i, b in mm: tokens.append(i); tokens.append(ord(b))
        else:
            tokens.append(LIT); tokens += len(seq).to_bytes(4,"little"); tokens += seq.encode()
    # 无损重建验证
    ti = 0; n = len(tokens)
    for flag, rname, pos, seq in chunk:
        t = tokens[ti]; ti += 1
        if t == MATCH: r = tpl[(rname, pos)]
        elif t == DELTA:
            cnt = int.from_bytes(tokens[ti:ti+2],"little"); ti += 2
            base = list(tpl[(rname, pos)])
            for _ in range(cnt):
                i = tokens[ti]; ti += 1; base[i] = chr(tokens[ti]); ti += 1
            r = "".join(base)
        else:
            ln = int.from_bytes(tokens[ti:ti+4],"little"); ti += 4
            r = tokens[ti:ti+ln].decode(); ti += ln
        if r != seq: return (None, None, False)
    assert ti == n
    return (tpl_lib, bytes(tokens), True)

for N in (17, 33, 64, 128):
    n = len(reads); size = (n + N - 1) // N
    total_tpl = total_tok = 0; allok = True
    for c in range(N):
        chunk = reads[c*size:(c+1)*size]
        if not chunk: continue
        tpl_lib, tok, ok = encode_chunk(chunk)
        if not ok: allok = False; break
        total_tpl += len(lzma.compress(tpl_lib, preset=9))
        total_tok += len(lzma.compress(tok, preset=9))
    tot = total_tpl + total_tok
    print(f"逐VBlock N={N:>3}: 模板{total_tpl} + token{total_tok} = {tot} B  无损={allok}  "
          f"vs 全局{GLOBAL_TOTAL} ({100*(tot-GLOBAL_TOTAL)/GLOBAL_TOTAL:+.1f}%)  vs grz2.876M ({100*(tot-2876244)/2876244:+.1f}%)")
