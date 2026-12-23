"""Medians of guard_bench.sh's runs: python guard_medians.py <out dir>

Prints median (min-max) over the rounds for before, after and after with FTZ on,
then after/before and the FTZ extra in ns. The n= rows are ns per call, the
others ns per value. Exit 1 unless every run has the same rows.
"""
import glob
import os
import re
import statistics
import sys

RUNS = ("before", "after", "after_ftz")
ROW = re.compile(r"(\S+\s+[\[(].*?[\])](?: \(probit\))?)\s+((?:[\d.]+\s*)+)$")
LONG = ["batch", "array", "local", "scalar"]
SHORT = ["n=1", "n=2", "n=3", "n=4", "n=7"]


def read(path):
    cols, out = LONG, {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            if "span in place" in line:
                cols = SHORT
            m = ROW.match(line)
            if m:
                band = re.sub(r"\s+", " ", m[1])
                for c, v in zip(cols, m[2].split(), strict=True):
                    out[(band, c)] = float(v)
    return out


def main():
    files = {r: sorted(glob.glob(os.path.join(sys.argv[1], f"r[0-9]_{r}.txt"))) for r in RUNS}
    data = {r: [read(p) for p in files[r]] for r in RUNS}
    keys = list(data["before"][0]) if data["before"] else []
    if not keys or len({len(v) for v in data.values()}) != 1 or any(
        list(d) != keys for v in data.values() for d in v
    ):
        sys.exit("runs are missing or do not have the same rows")
    print(f"{len(data['before'])} rounds, median (min-max), ns")
    print(f"{'band':27s}{'shape':8s}" + "".join(f"{r:>22s}" for r in RUNS)
          + f"{'after/before':>14s}{'FTZ extra':>11s}")
    for k in keys:
        x = [[d[k] for d in data[r]] for r in RUNS]
        m = [statistics.median(v) for v in x]
        cells = "".join(f"{f'{q:.1f} ({min(v):.1f}-{max(v):.1f})':>22s}" for q, v in zip(m, x))
        print(f"{k[0]:27s}{k[1]:8s}{cells}{m[1] / m[0]:14.2f}{m[2] - m[1]:+11.1f}")


if __name__ == "__main__":
    main()
