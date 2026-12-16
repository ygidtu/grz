#!/usr/bin/env python3
# 坐实"逐 VBlock + unmapped/mapped 分离"设计的收益（grz 真正要实现的形态）：
#   每 VBlock：unmapped 序列→4bit全序列(照 grz 现状)；mapped→per-block 首读模板库 + MATCH/DELTA/LIT 差分。
#   对比：grz 现状全列 / 全局模板原型 / 逐块混合(pervb)。决定架构走逐块还是全局。
import subprocess, collections, lzma, sys, time, re
from collections import Counter

from pathlib import Path
BAM = str(Path(__file__).resolve().parents[2] / ".." / "genozip-official" / "bench" / "rep.bam")
GRZ_SEQ = 2_891_248          # grz 现状 SEQ_PACKED 实测
SEQ_TABLE = b"=ACMGRSVTWYHKDBN"
MATCH, DELTA, LIT = 0, 1, 2

def pack4bit(seqs):
    out = bytearray()
    for s in seqs:
        acc = 0; n = 0
        for ch in s:
            nib = SEQ_TABLE.find(ord(ch))
            if nib < 0: nib = 15
            acc = (acc << 4) | nib; n += 1
            if n == 2: out.append(acc); acc = 0; n = 0
        if n == 1: out.append(acc << 4)
    return bytes(out)

t0 = time.time()
p = subprocess.run(["samtools", "view", BAM], capture_output=True, text=True)
reads = []
for line in p.stdout.splitlines():
    f = line.split("\t")
    if len(f) < 10: continue
    reads.append((int(f[1]), f[2], int(f[3]), f[9]))   # flag, rname, pos(int), seq
print(f"[{time.time()-t0:.0f}s] {len(reads)} reads")

def ck(key):  # 模板库排序：染色体数字序 + pos
    r, pos = key
    m = re.match(r"chr(\d+|M|X|Y)", r)
    if not m: return (99, pos)
    g = m.group(1)
    return ({"M":23,"X":24,"Y":25}.get(g, int(g) if g.isdigit() else 99), pos)

def encode_chunk(chunk):
    """返回 (总字节, 是否无损)。unmapped→4bit全序列；mapped→首读模板库+差分。"""
    # 首读模板（块内文件序，单遍）
    tpl = {}
    for flag, rname, pos, seq in chunk:
        if not (flag & 4):
            k = (rname, pos)
            if k not in tpl: tpl[k] = seq
    keys = sorted(tpl.keys(), key=ck)
    tpl_lib = pack4bit([tpl[k] for k in keys])
    # unmapped 全序列 + mapped 差分 token
    unmapped = bytearray()
    tokens = bytearray()
    nm = nd = nlit = 0; mm_tot = 0
    for flag, rname, pos, seq in chunk:
        if flag & 4:
            unmapped += pack4bit([seq])          # 逐条 4bit（对齐每条）
            continue
        T = tpl.get((rname, pos))
        if seq == T:
            tokens.append(MATCH); nm += 1
        elif len(seq) == len(T) and len(seq) <= 255:
            mm = [(i, seq[i]) for i in range(len(seq)) if seq[i] != T[i]]
            tokens.append(DELTA); tokens += len(mm).to_bytes(2, "little")
            for i, b in mm: tokens.append(i); tokens.append(ord(b))
            nd += 1; mm_tot += len(mm)
        else:
            tokens.append(LIT); tokens += len(seq).to_bytes(4, "little"); tokens += seq.encode()
            nlit += 1
    z = len(lzma.compress(tpl_lib, preset=9)) + len(lzma.compress(bytes(unmapped), preset=9)) + len(lzma.compress(bytes(tokens), preset=9))
    # 无损验证：重建每条（unmapped 逐条 4bit 解包；mapped 模板+差分）
    ti = 0; tn = len(tokens)
    ufb = bytes(unmapped); off = 0
    for flag, rname, pos, seq in chunk:
        if not (flag & 4): continue
        L = len(seq); nb = (L + 1) // 2
        rec = []
        for j in range(L):
            byte = ufb[off + j // 2]
            nib = (byte >> 4) if j % 2 == 0 else (byte & 0xf)
            rec.append(chr(SEQ_TABLE[nib]))
        off += nb
        if "".join(rec) != seq: return (z, False)
    for flag, rname, pos, seq in chunk:
        if flag & 4: continue
        T = tpl[(rname, pos)]
        t = tokens[ti]; ti += 1
        if t == MATCH: r = T
        elif t == DELTA:
            cnt = int.from_bytes(tokens[ti:ti+2], "little"); ti += 2
            base = list(T)
            for _ in range(cnt):
                i = tokens[ti]; ti += 1; base[i] = chr(tokens[ti]); ti += 1
            r = "".join(base)
        else:
            ln = int.from_bytes(tokens[ti:ti+4], "little"); ti += 4
            r = tokens[ti:ti+ln].decode(); ti += ln
        if r != seq: return (z, False)
    assert ti == tn
    return (z, True)

for N in (32, 64, 128):
    size = (len(reads) + N - 1) // N
    tot = 0; allok = True
    for c in range(N):
        ch = reads[c*size:(c+1)*size]
        if not ch: continue
        z, ok = encode_chunk(ch)
        tot += z
        if not ok: allok = False
    print(f"逐VBlock分离 N={N:>3}: {tot} B  无损={allok}  vs grz {GRZ_SEQ}: {100*(tot-GRZ_SEQ)/GRZ_SEQ:+.1f}%  vs 全局2375072: {100*(tot-2375072)/2375072:+.1f}%  [{time.time()-t0:.0f}s]")
