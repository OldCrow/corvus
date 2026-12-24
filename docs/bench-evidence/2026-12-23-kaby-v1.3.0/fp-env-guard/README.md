# Kaby Lake (AVX2), #137: cost of the FTZ/DAZ entry guard

2026-12-23 11:18-11:23 local, i7-7820HQ, macOS 13.7.8, active target `AVX2`
asserted, AppleClang 15.0.0, system Highway 1.4.0, Release.

- **Before:** `dev/v1.3.0` at `1bf1e73` (no guard), built from `git archive`
  with the current `tests/bench_span1.cpp` copied in.
- **After:** `fd9c966`.

Method: `tools/audit/guard_bench.sh`, three alternating rounds, gate 8%. The
user's indexing, media and sync processes (list in `environment.txt`, approved
for this run) were suspended while each run gated and measured. Screen locked,
AC power. All nine runs gated at the first attempt, 2.58 to 6.69%.

## ns per value, median of three rounds

| | before | after | after, FTZ on |
|---|---:|---:|---:|
| `erf` [-3, 3], batch of 4096 | 6.4 | 6.4 | 6.4 |
| `erf`, span of one, local | 33.6 | 34.3 | 36.8 |
| `erf`, scalar entry point | 30.5 | 29.8 | 33.8 |
| `exp` [-20, 20], batch | 7.3 | 7.3 | 7.3 |
| `exp`, span of one, local | 35.2 | 35.7 | 39.5 |
| `exp`, scalar entry point | 32.5 | 32.8 | 35.9 |
| `lgamma` [1, 21], scalar | 98.5 | 104.3 | 101.4 |
| `erfinv` [-0.5, 0.5], scalar | 45.8 | 46.5 | 49.6 |
| `erfcinv` (0, 2), scalar | 101.9 | 101.8 | 104.0 |

**Default mode:** 0.7 to 4.7 ns per call at n = 1 (`erfinv` central is the
4.7, 1.08x, in all three rounds), and -0.5 to +1.1 ns at n = 2 to 7. The long
table's one-value cells move by -2.2 to +6.9 ns, which is within its spread
(below).

**FTZ on:** 1.7 to 6.8 ns more per call at n = 1, 2.0 to 30.3 ns at n = 2 to 7.
The largest of those (`erfinv` n = 7 +30.3, `erf` n = 3 +17.9, `erfcinv` n = 7
+16.2, `exp` n = 3 +14.6) have rounds 14 to 35 ns apart, so they are not
established as a steady cost.

The n = 1 extra is like Ivy Bridge's (2.6 to 7.2 ns) and Zen 4's (about 2 to
12), not the M1's (42 to 79). K and M both run macOS and AppleClang, so the
M1's cost comes from its CPU.

## Spread

- Many long-table cells read at one of two levels about 5% apart from process
  to process (PERFORMANCE.md §5, speed modes). `lgamma` scalar is an example:
  98.4 to 103.8 before, 99.1 to 104.4 after. Its 104.3 against 98.5 is a level,
  not the guard.
- `r3_after` had 8.59% ambient just before the bench. It holds the two largest
  outliers, `erf` array 52.3 and `erfinv` wide local 151.4; the medians do not
  use them.
- `r3_before` reads `erfinv` central n = 7 at 147.3 against 120.8 and 120.9.

Full tables: `medians.txt`, `r*_*.txt`.
