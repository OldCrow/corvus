# Ivy Bridge (SSE4), #137: cost of the FTZ/DAZ entry guard

2026-12-23 07:47-07:57 local, i7-3820QM, Linux Mint 22.3, active target
`SSE4` asserted, clang 18.1.3, Highway 1.4.0 (fetched), Release.

- **Before:** `dev/v1.3.0` at `1bf1e73` (no guard), built from `git archive`
  with the current `tests/bench_span1.cpp` copied in.
- **After:** the library at `2ea73e5`. `environment.txt` prints `daad9e4`,
  the checkout's commit at run time, which changes no library or test source.

Method: `tools/audit/guard_bench.sh`, three alternating rounds, from a plain
terminal with Claude closed, no process suspended. Two sittings, 18 runs, all
gated at the first attempt with ambient CPU at 0.00 or 1.00%:

- **As the runbook gives it** (this folder).
- **Pinned to CPU 2 and warmed for 2 s** (`../fp-env-guard-warm/`), as in
  pass 2 of `../../../2026-11-27-ivybridge-v1.2.1/README.md`, because a core
  coming up from idle makes the first band read slow here.

## ns per value, median of three rounds, pinned and warmed

| | before | after | after, FTZ on |
|---|---:|---:|---:|
| `erf` [-3, 3], batch of 4096 | 7.6 | 7.6 | 7.9 |
| `erf`, span of one, local | 21.2 | 22.4 | 26.7 |
| `erf`, scalar entry point | 17.8 | 18.7 | 23.5 |
| `exp` [-20, 20], batch | 7.5 | 7.6 | 7.6 |
| `exp`, span of one, local | 21.2 | 22.1 | 25.6 |
| `exp`, scalar entry point | 17.4 | 17.8 | 23.5 |
| `lgamma` [1, 21], scalar | 82.7 | 84.0 | 87.9 |
| `erfinv` [-0.5, 0.5], scalar | 76.8 | 78.6 | 83.4 |
| `erfcinv` (0, 2), scalar | 114.1 | 115.5 | 119.7 |

**Default mode:** 0.4 to 2.2 ns per value on the long table's one-value
shapes (1.08x at worst, `exp` array), 1.2 to 4.2 ns per call at n = 1, at most
2.9 ns per call at n = 2 to 7. Batches move by 0.1 ns or less.

**FTZ on:** 2.6 to 7.2 ns more per one-value call. The largest cells at n = 2
to 7 (`erfcinv` n = 7 +33.0, `erf` n = 4 +19.7 and n = 7 +18.7) are not a
steady cost: their three rounds span 18 to 35 ns, and the runbook sitting
reads -0.3, -1.1 and -4.7 there.

## Spread

- The two sittings' medians agree within 0.1 ns on every one-value `erf` and
  `exp` cell of the long table.
- The runbook sitting reads the first band slow in all three trees, as
  v1.2.1's pass 1 did: `erfinv` central batch 53.4 to 54.8, against 37.0
  pinned.
- `erf` at n = 4 and n = 7 reads at two levels across processes (after:
  43.8 to 52.8 and 77.1 to 89.0 in the runbook sitting). v1.2.1's leg saw the
  same on `erf` n = 7; the cause is not known.

Full tables: `medians.txt` in both folders, `r*_*.txt`.
