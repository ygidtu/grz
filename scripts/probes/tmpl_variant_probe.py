#!/usr/bin/env python3
# 模板段编码变体探针：per-VBlock first-read 模板库，4 种存法（首现/排序 × ASCII/4bit），
# 按"修复后布局"估算序列总字节：模板段 + 扁平流（unmapped+长度不符，pack_seq_4bit 式）+ token 段（MATCH/DELTA）。
# 对照：现接线实测 模板886,688+blob2,116,856=3,003,544；no-selfref SEQ_PACKED 2,891,248；旧原型(排序4bit) 2,588,552。
import subprocess, lzma, time
from collections import OrderedDict

from pathlib import Path
BAM = str(Path(__file__).resolve().parents[2] / ".." / "genozip-official" / "bench" / "rep.bam")
SEQ_TABLE = "=ACMGRSVTWYHKDBN"
GRZ_SEQ = 2_891_248

def varint(n):
    out = bytearray()
    while True:
        b = n & 0x7F; n >>= 7
        if n: out.append(b | 0x80)
        else: out.append(b); break
    return bytes(out)

def pack4_read(s):  # 单条 4bit（奇数长度尾 nibble 补零），同 grz pack_seq_4bit 数据部
    out = bytearray()
    for i in range(0, len(s), 2):
        hi = SEQ_TABLE.find(s[i])
        if hi < 0: hi = 15
        lo = SEQ_TABLE.find(s[i+1]) if i + 1 < len(s) else -1
        if lo < 0: lo = 0
        out.append((hi << 4) | lo)
    return bytes(out)

def pack_seq_4bit_style(seqs):  # grz pack_seq_4bit 全式：count + 每条 varint 长度 + 打包数据
    out = bytearray(varint(len(seqs)))
    for s in seqs: out += varint(len(s))
    for s in seqs: out += pack4_read(s)
    return bytes(out)

def pack_columns_style(seqs):  # grz pack_columns：每条 [varint len][ascii]
    out = bytearray()
    for s in seqs: out += varint(len(s)); out += s.encode()
    return bytes(out)

t0 = time.time()
p = subprocess.run(["samtools", "view", BAM], capture_output=True, text=True)
reads = []
for line in p.stdout.splitlines():
    f = line.split("\t")
    if len(f) < 10: continue
    reads.append((int(f[1]), f[2], int(f[3]), f[9]))
print(f"[{time.time()-t0:.0f}s] {len(reads)} reads")

import re
def ck(key):  # (rname,pos) 排序键：染色体数字序
    m = re.match(r"chr(\d+|M|X|Y)", key[0])
    if not m: return (99, key[1])
    g = m.group(1)
    return ({"M":23,"X":24,"Y":25}.get(g, int(g) if g.isdigit() else 99), key[1])

N = 32
size = (len(reads) + N - 1) // N
tot = {k: 0 for k in ("fa_ascii","fa_4bit","so_ascii","so_4bit")}
flat_tot = tok_tot = 0
n_flat = n_tok = n_match = n_delta = 0
for c in range(N):
    ch = reads[c*size:(c+1)*size]
    if not ch: continue
    # first-read 模板（文件序；mapped = flag&4==0 且 refid/pos 有效——此处 ref_id 用 rname 代替）
    tpl = OrderedDict()
    for flag, rn, pos, seq in ch:
        if not (flag & 4):
            k = (rn, pos)
            if k not in tpl: tpl[k] = seq
    keys_sorted = sorted(tpl.keys(), key=ck)
    fa = [tpl[k] for k in tpl]
    so = [tpl[k] for k in keys_sorted]
    z = {
        "fa_ascii": len(lzma.compress(pack_columns_style(fa), preset=9)),
        "fa_4bit":  len(lzma.compress(pack_seq_4bit_style(fa), preset=9)),
        "so_ascii": len(lzma.compress(pack_columns_style(so), preset=9)),
        "so_4bit":  len(lzma.compress(pack_seq_4bit_style(so), preset=9)),
    }
    for k in tot: tot[k] += z[k]
    # 扁平流：unmapped + mapped 长度不符；token：MATCH/DELTA
    flat = []; tok = bytearray()
    for flag, rn, pos, seq in ch:
        if flag & 4:
            flat.append(seq); n_flat += 1; continue
        T = tpl[(rn, pos)]
        if seq == T:
            tok.append(1); n_tok += 1; n_match += 1
        elif len(seq) == len(T):
            mm = [(i, seq[i]) for i in range(len(seq)) if seq[i] != T[i]]
            tok.append(2); tok += varint(len(mm))
            for i, b in mm: tok += varint(i); tok.append(ord(b))
            n_tok += 1; n_delta += 1
        else:
            flat.append(seq); n_flat += 1
    fz = len(lzma.compress(pack_seq_4bit_style(flat), preset=9))
    tz = len(lzma.compress(bytes(tok), preset=9))
    flat_tot += fz; tok_tot += tz
    print(f"  chunk {c:>2}: tmpl {z} flat {fz} tok {tz} [{time.time()-t0:.0f}s]", flush=True)

print(f"\n扁平流(unmapped+长度不符) 合计 {flat_tot} B（{n_flat} 条, MATCH {n_match}/DELTA {n_delta}）")
print(f"token 段合计 {tok_tot} B")
print(f"{'模板变体':<10} {'模板段':>10} {'+flat+tok':>10}  vs grz {GRZ_SEQ}")
for k in ("fa_ascii","fa_4bit","so_ascii","so_4bit"):
    t = tot[k] + flat_tot + tok_tot
    print(f"{k:<10} {tot[k]:>10} {t:>10}  {100*(t-GRZ_SEQ)/GRZ_SEQ:+.1f}%")
print(f"对照：现接线 3,003,544 | no-selfref {GRZ_SEQ} | 旧原型(排序4bit,LIT在token) 2,588,552")
