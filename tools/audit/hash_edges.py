"""Hash edge_probe results per tier and function, and compare with Z's.

Usage:
  python hash_edges.py <edges.txt> <results.tsv>                 # print hashes
  python hash_edges.py <edges.txt> <results.tsv> --expect <file> [--as <tier>]

<edges.txt> comes from gen_edges.py, <results.tsv> from edge_probe. Each hash
covers the (edges line, result bits) pairs of one function on one tier, so a
mismatch names the function. --expect compares every tier in the results with
the same tier in <file>; --as compares every tier with that tier of <file>
instead (NEON on M against Z's AVX3_ZEN4). The edges file's own hash must
match too, or the rows are not the same rows. Exit 1 on any mismatch, on a
function missing from the results, and on empty results.
"""
import hashlib
import sys
from collections import defaultdict


def edges_hash_and_fns(path):
    h = hashlib.sha256()
    fns = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            h.update(line.encode() + b"\n")
            fns.append(line.split(" ", 1)[0])
    return h.hexdigest(), fns


def result_hashes(path, fns):
    rows = defaultdict(list)
    with open(path, encoding="utf-8") as f:
        for line in f:
            tier, ln, bits = line.split()
            rows[(tier, fns[int(ln)])].append((int(ln), bits))
    out = {}
    for key, rs in rows.items():
        rs.sort()
        h = hashlib.sha256()
        for ln, bits in rs:
            h.update(f"{ln} {bits}\n".encode())
        out[key] = (len(rs), h.hexdigest())
    return out


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    eh, fns = edges_hash_and_fns(argv[1])
    got = result_hashes(argv[2], fns)
    if "--expect" not in argv:
        print(f"edges {len(fns)} {eh}")
        for (tier, fn), (n, h) in sorted(got.items()):
            print(f"{tier} {fn} {n} {h}")
        return 0
    want_edges, want = None, {}
    with open(argv[argv.index("--expect") + 1], encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if p[0] == "edges":
                want_edges = p[2]
            else:
                want[(p[0], p[1])] = (int(p[2]), p[3])
    as_tier = argv[argv.index("--as") + 1] if "--as" in argv else None
    bad = 0
    if not got:
        print("no results to compare")
        bad += 1
    for tier in sorted({t for t, _ in got}):
        for fn in sorted(set(fns)):
            if (tier, fn) not in got:
                print(f"{tier} {fn}: missing from the results")
                bad += 1
    if eh != want_edges:
        print(f"edges file differs from the expected one ({eh[:12]} vs {str(want_edges)[:12]})")
        bad += 1
    for (tier, fn), v in sorted(got.items()):
        w = want.get((as_tier or tier, fn))
        if w is None:
            print(f"{tier} {fn}: no expected hash for {as_tier or tier}")
            bad += 1
        elif w != v:
            print(f"{tier} {fn}: DIFFERS from {as_tier or tier} (rows {v[0]} vs {w[0]})")
            bad += 1
    print(f"{len(got)} (tier, function) groups compared, {bad} differ")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
