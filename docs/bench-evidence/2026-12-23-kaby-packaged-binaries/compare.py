#!/usr/bin/env python3
"""Medians and spread of quiet_bench passes; optionally one set against another.

  compare.py <results dir> <version>                     medians and spread
  compare.py <A dir> <A version> <B dir> <B version>     B / A, median ns

A results dir holds r<N>-<version>/quiet_bench_bench_*.txt. Every decimal
ns figure is one cell, keyed by its place in the output; speedups (3.61x) are
ignored. Cells in a "libm" column are the OS's own code, not corvus's.
"""
import glob, os, re, sys
from statistics import median

def cells(path):
    out, head, sect = {}, "", ""
    for i, line in enumerate(open(path, encoding="utf-8", errors="replace")):
        s = re.sub(r"[\[(][^\])]*[\])]", "", line)
        nums = re.findall(r"(?<![\w.])\d+\.\d+(?![\w.])", s)
        if not nums:
            if "ns" in line or "fn" in line.split():
                head = line
            elif line.strip():
                sect = line.strip().split(":")[0][:44]
            continue
        libm = "libm ns" in head
        lab = re.split(r"\s{2,}\d+\.\d|:\s+\d", line.strip())[0][:34]
        for j, x in enumerate(nums):
            out[(i, j)] = (float(x), libm and j == 1, f"{sect} | {lab} | col {j+1}")
    return out

def load(d, v):
    r = {}
    for p in sorted(glob.glob(f"{d}/r*-{v}")):
        for f in glob.glob(f"{p}/quiet_bench_bench_*.txt"):
            b = os.path.basename(f)[18:-4]
            for k, (x, libm, lab) in cells(f).items():
                r.setdefault((b, *k), ([], libm, lab))[0].append(x)
    if not r: sys.exit(f"no results for {v} in {d}")
    return r

def spread(x): return (max(x) - min(x)) / median(x) * 100

if len(sys.argv) not in (3, 5): sys.exit(__doc__)
A = load(*sys.argv[1:3])
n = {len(v[0]) for v in A.values()}
print(f"{sys.argv[2]}: {len(A)} cells, passes per cell {sorted(n)}")
if len(sys.argv) == 3:
    for b in sorted({k[0] for k in A}):
        s = sorted(spread(v[0]) for k, v in A.items() if k[0] == b)
        print(f"  {b:10s} {len(s):4d} cells  spread median {median(s):5.1f}%  max {s[-1]:5.1f}%")
    for k, v in A.items():
        if spread(v[0]) > 15: print(f"  >15%: {k[0]} | {v[2]} | {v[0]}")
else:
    B = load(*sys.argv[3:5])
    if set(A) != set(B): print(f"  {len(set(A) ^ set(B))} cells are in only one set")
    for libm in (False, True):
        print("libm (the OS's)" if libm else "corvus", "  B/A: median, min, max over cells")
        for b in sorted({k[0] for k in A}):
            q = sorted(median(B[k][0]) / median(A[k][0]) for k in A
                       if k in B and k[0] == b and A[k][1] == libm)
            if q: print(f"  {b:10s} {len(q):4d}  {median(q):6.3f} {q[0]:6.3f} {q[-1]:6.3f}")
