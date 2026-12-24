# Zen 4, #137: cost of the FTZ/DAZ entry guard

2026-12-21, Asus TUF A16 (Ryzen 7 7445HS, Windows 11), active target
`AVX3_ZEN4`, clang-cl 23.1.7, Release. Power plan Turbo, screen locked.

- **Before:** `dev/v1.3.0` at `1bf1e73` (no guard), built from `git archive`.
- **After:** the guard as committed: `src/fp_env.h`, a guard in all 54
  public entry points, `Fence()` on every scalar argument and result,
  dispatched Impls `HWY_NOINLINE`.

Both link the library only and run the same `tests/bench_span1.cpp` (with
its new `scalar` column and `CORVUS_BENCH_FTZ` switch). Three rounds, the
trees alternating; each process launched directly and opted out of power
throttling, behind a gate of total CPU under 8% in two 5-second samples
and a fixed integer loop timing the clock. `run.log` has every launch:
gates 1.9 to 5.5%, probes 630 to 648 ms. `quiet.ps1.txt` is the script.

`r*_after_ftz.txt` and `r*_before_ftz.txt` run with FTZ and DAZ on.
`before` under FTZ returns wrong results for tiny arguments; its timing is
shown only for the record.

## ns per value, median of three rounds

| | before | after | after, FTZ on |
|---|---:|---:|---:|
| `erf` [-3, 3], batch of 4096 | 1.7 | 1.7 | 1.7 |
| `erf`, span of one, local | 15.9 | 17.4 | 28.2 |
| `erf`, scalar entry point | 13.7 | 15.9 | 26.6 |
| `exp` [-20, 20], batch | 1.3 | 1.3 | 1.3 |
| `exp`, span of one, local | 14.9 | 15.6 | 26.7 |
| `exp`, scalar entry point | 12.3 | 13.8 | 25.5 |
| `lgamma` [1, 21], scalar | 50.6 | 53.1 | 60.7 |
| `erfinv` [-0.5, 0.5], scalar | 27.6 | 28.2 | 30.3 |
| `erfcinv` (0, 2), scalar | 65.0 | 68.3 | 73.6 |

Default mode: about 0.5 to 2.5 ns per call (reading MXCSR and the
compiler barriers), 1.01 to 1.05x on the heavier functions and up to
1.16x on the cheapest single calls; batch unchanged. FTZ on: about 10 to
12 ns more per call (two MXCSR writes); batch unchanged. Full tables:
`r*_*.txt`.

A first run of an earlier version of the guard (no `Fence()`) was
discarded: the SSE2 cap's `test_fp_env` showed that version let a
single-target build move arithmetic outside the guard.

## Who turns FTZ on (`ftz_startup.txt`), 2026-12-23

`tools/audit/ftz_probe.cpp`, clang-cl 23.1.7, Turbo plan.

| | clang-cl 23.1.7, Windows 11 |
|---|---|
| plain, `/fp:fast`, `-ffast-math`, `-Ofast` | all start with FTZ and DAZ off |
| new thread | does not inherit |
| `fesetenv(FE_DFL_ENV)`, then `fesetenv(saved)` | clears, restores |

One switch around no work (`switch` less `no switch`, k = 0) costs 9.5 to
10.9 ns, in line with the 10 to 12 ns above. The machine was not quiet: total
CPU read 17.6 and 20.2% just before the cost tables. The three processes agree
within 0.3 ns, except the third's k = 0 `no switch` (4.9 against 3.3). Not
covered: a `-ffast-math` DLL, and MSVC `cl`.
