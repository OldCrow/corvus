# M1 (NEON), #137: cost of the FTZ/DAZ entry guard

2026-12-22 21:01-21:08 local, Mac Mini M1 (macOS 27.3), active target `NEON`
asserted, AppleClang 21.0.0, system Highway 1.4.0, Release.

- **Before:** `dev/v1.3.0` at `1bf1e73` (no guard), built from `git archive`
  with the current `tests/bench_span1.cpp` copied in.
- **After:** `42e62cd` (the guard reads FPCR on entry, and writes it only
  when a flush mode is on).

Method: `../../2026-11-26-m1-v1.2.1/README.md`. Three rounds, the first tree
alternating; `tools/quiet_bench.sh -t NEON -m 8 -w 5 bench_span1` in a fresh
process, gated on ambient CPU below 8% over two 10-second windows. The
user's indexing, media and sync processes (list in `environment.txt`,
approved for this run) were suspended with SIGSTOP before each run and
resumed after each round. `run.log` has every launch: gates 2.9 to 7.4%, all
nine at the first attempt. `r*_after_ftz.txt` ran with `CORVUS_BENCH_FTZ=1`.
`quiet_run.sh.txt` is the script.

## ns per value, median of three rounds

| | before | after | after, FTZ on |
|---|---:|---:|---:|
| `erf` [-3, 3], batch of 4096 | 2.0 | 2.0 | 2.0 |
| `erf`, span of one, local | 8.5 | 8.6 | 51.0 |
| `erf`, scalar entry point | 6.0 | 6.3 | 48.3 |
| `exp` [-20, 20], batch | 2.3 | 2.3 | 2.3 |
| `exp`, span of one, local | 8.3 | 8.5 | 52.8 |
| `exp`, scalar entry point | 6.1 | 6.4 | 50.9 |
| `lgamma` [1, 21], scalar | 36.5 | 36.6 | 105.6 |
| `erfinv` [-0.5, 0.5], scalar | 30.1 | 30.4 | 97.0 |
| `erfcinv` (0, 2), scalar | 52.9 | 53.8 | 124.3 |

**Default mode:** at most 0.9 ns per value on the long table (1.05x at
worst, `erf` and `exp` scalar) and at most 1.2 ns per call on the short
spans (`erfinv` central, n = 1); batch unchanged. Less than Zen 4's 0.5 to
2.5 ns.

**FTZ on: about 42 to 79 ns more per call**, against 10 to 12 ns on Zen 4;
batch unchanged. A single `erf` or `exp` call costs 6 to 8 times as much.
This is the restore path's two FPCR writes. The extra is larger on `erfinv`,
`erfcinv` and `lgamma` (about 60 to 79 ns) than on `erf` and `exp` (about 42
to 48 ns). `tools/audit/ftz_probe.cpp`, run afterwards (`ftz_startup.txt`),
shows a likely reason: a switch around no work costs about 26 ns, and about
83 ns around a chain of 40 multiply-adds, so a mode change also stops one
call overlapping the next. Two writes that change nothing cost 7 ns or less.

AppleClang 21 never starts a program with FTZ on: not with `-ffast-math` or
`-Ofast`, nor with a shared library linked with `-ffast-math`. New threads
do not inherit it. So on this platform only code that sets the mode itself
pays this.

Full tables: `medians.txt`, `r*_*.txt`.

## Spread

Rounds 2 and 3 agree within 0.5 ns on most cells. In round 1 the first
bands of the default-mode runs, both trees, read high (`erfinv` central
scalar 55.6 before, 38.7 after, against 28.2 to 30.4 later); the medians
rest on the other two rounds. `erfinv` central batch reads 14.3 or 15.5,
the two-mode band of PERFORMANCE.md §5.

## First sitting, no result

2026-12-22 17:06-20:47: 31 gate attempts, none passed (ambient 8.1 to 33%),
so nothing was timed and its logs are not kept. `WallpaperAerialsExtension` had
been decoding video since boot (about 28% of a core, plus 11% in its
`VTDecoderXPCService`), and went on after the wallpaper was set to a still
image. With the user's approval it was terminated before the second
sitting. The script then gained a stop after three failed gates in a row.
