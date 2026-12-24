#!/usr/bin/env python3
"""Print PERFORMANCE.md's per-band cost table and batching-gain table.

  python3 docs/bench-evidence/perf_tables.py

Each column is one gated quiet_bench pass (SRC). OVERRIDE lists the cells taken
from elsewhere, with the reason.
"""
import re
from pathlib import Path

E = Path(__file__).resolve().parent
SRC = {
    "Zen 4": E / "2026-11-01-zen4-v1.2.0/pass2",
    "Coffee Lake": E / "2026-12-23-coffeelake-v1.3.0/bench/pass2",
    "Kaby Lake": E / "2026-11-01-kaby-v1.2.0/pass2",
    "Ivy Bridge": E / "2026-11-11-ivybridge-v1.2.0/pass2",
    "M1": E / "2026-11-01-m1-v1.2.0/pass2",
}
# (bench, row): row index in the bench's output, or (row, column) for the inverses.
ROWS = [
    ("`digamma` (0, 1)", "digamma", 0), ("`digamma` [1, 2)", "digamma", 1),
    ("`digamma` [2, 8)", "digamma", 2), ("`digamma` x ≥ 8", "digamma", 3),
    ("`digamma` x < 0", "digamma", 4),
    ("`trigamma` (0, 1)", "trigamma", 0), ("`trigamma` [1, 2)", "trigamma", 1),
    ("`trigamma` [2, 8)", "trigamma", 2), ("`trigamma` x ≥ 8", "trigamma", 3),
    ("`trigamma` x < 0", "trigamma", 5),
    ("`i0` / `i1`, 0 < x ≤ 8", "bessel", 0), ("`i0` / `i1`, 8 < x ≤ 700", "bessel", 4),
    ("`i0` / `i1`, both regions, mixed sign", "bessel", 8),
    ("`erfinv` [−0.5, 0.5]", "erfinv", 1), ("`erfinv` [−0.999, 0.999]", "erfinv", 3),
    ("`erfcinv` [0.5, 1.5]", "erfinv", 5), ("`erfcinv` [1e−6, 0.5]", "erfinv", 7),
    ("`erfcinv` subnormal input", "erfinv", 9),
    ("`gamma_p` R1 series, a in [2, 19]", "gamma", 1),
    ("`gamma_q` R2 fraction, a in [2, 19]", "gamma", 3),
    ("`gamma_p` R3 ridge, a in [50, 10⁶]", "gamma", 5),
    ("`gamma_q` R4, a in [0.05, 1.5]", "gamma", 7),
    ("`beta_p` R1 series", "beta", 0), ("`beta_q` R2 fraction", "beta", 1),
    ("`beta_q` R2, one shape ≥ 2⁴⁷", "beta", 5), ("`beta_p` R3 ridge", "beta", 2),
    ("`beta_q` R4, one tiny shape", "beta", 3), ("`beta_p` R4, result near 1", "beta", 4),
    ("`lbeta`, main band", "lbeta", 0), ("`lbeta`, both shapes huge", "lbeta", 1),
    ("`gamma_p_inv` / `gamma_q_inv`, deep-small", "gammainv", (0, 1)),
    ("… a < 20, near the median", "gammainv", (1, 1)), ("… a < 20, deep tail", "gammainv", (2, 1)),
    ("… a ≥ 20, ridge", "gammainv", (3, 1)), ("… a ≥ 20, deep tail", "gammainv", (4, 1)),
    ("`beta_p_inv` / `beta_q_inv`, deep-small", "betainv", (0, 1)),
    ("… both shapes tiny", "betainv", (6, 1)), ("… moderate shapes", "betainv", (2, 1)),
    ("… ridge", "betainv", (3, 1)), ("… skewed shapes", "betainv", (4, 1)),
    ("… skewed, gamma-limit", "betainv", (5, 1)),
]
OVERRIDE = {  # Zen 4 cells
    # pass 2 ran this first band slow (PERFORMANCE.md, "The first milliseconds"); pass 1
    ("trigamma", 0): "10.4",
    # v1.2.0 loaded a constant from an unmapped page; 2026-12-21-zen4-v1.3.0 and
    # (tail band, over 2^[-26, -1]) 2026-11-26-zen4-v1.2.1/r1_fix_cold.txt
    ("erfinv", 5): "3.5 ‡", ("erfinv", 7): "14.2 ‡", ("erfinv", 9): "31.6 ‡",
}
FAMILIES = [
    ("`gamma_p` / `gamma_q`", "gamma"), ("`beta_p` / `beta_q`", "beta"), ("`digamma`", "digamma"),
    ("`trigamma`", "trigamma"), ("`i0` / `i1` / `i0e` / `i1e`", "bessel"), ("`lbeta`", "lbeta"),
    ("`erfinv` / `erfcinv`", "erfinv"),
    ("`gamma_p_inv` / `gamma_q_inv`", "gammainv"), ("`beta_p_inv` / `beta_q_inv`", "betainv"),
]


def cells(path):
    out = []
    for line in path.read_text(errors="replace").splitlines():
        n = re.findall(r"(?<![\w.])\d+\.\d+(?![\w.])", re.sub(r"[\[(][^\])]*[\])]", "", line))
        if n:
            out.append([float(x) for x in n])
    return out


def fmt(x):
    return f"{x:,.0f}" if x >= 100 else f"{x:.0f}" if x >= 20 else f"{x:.1f}"


def main():
    data = {(m, b): cells(d / f"quiet_bench_bench_{b}.txt")
            for m, d in SRC.items() for b in {f[1] for f in FAMILIES}}
    print("| ns per element | " + " | ".join(SRC) + " |\n|---|" + "---:|" * len(SRC))
    for label, bench, row in ROWS:
        out = []
        for m in SRC:
            if m == "Zen 4" and (bench, row) in OVERRIDE:
                out.append(OVERRIDE[bench, row])
            elif isinstance(row, tuple):
                out.append(" / ".join(fmt(x) for x in data[m, bench][row[0]][:2]))
            else:
                out.append(fmt(data[m, bench][row][0]))
        print(f"| {label} | " + " | ".join(out) + " |")
    print("\n| batching gain | " + " | ".join(SRC) + " |\n|---|" + "---:|" * len(SRC))
    for label, bench in FAMILIES:
        out = []
        for m in SRC:
            r = [c[-1] / c[0] for c in data[m, bench]]
            out.append(f"{min(r):.1f}–{max(r):.1f}×")
        print(f"| {label} | " + " | ".join(out) + " |")


if __name__ == "__main__":
    main()
