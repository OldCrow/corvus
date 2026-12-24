# Coffee Lake (AVX2), v1.3.0 fleet runbook and first timings

2026-12-23, C: MacBookPro16,1, i9-9880H (8 cores, 16 threads; AVX2, FMA;
stepping 13, microcode 0x104), macOS 26.7.5 (25G450), AppleClang 21.0.0
(clang-2100.1.1.101), MacPorts Highway 1.4.0, CMake 3.31.12, Ninja 1.13.2.
`dev/v1.3.0` at `e520e35`, Release, `CORVUS_WERROR=ON`, no source changed. C is
an optional machine: no release gate waits for it. These are its first corvus
results, and the fleet's only x86-64 macOS leg above both supported floors.

| Step | Result |
|---|---|
| 1. Gates, tier asserted, AVX2 / SSE4 / SSSE3 / SSE2 | 44/44 each, 0 warnings, `fp_env` ran |
| 1. Criterion 4, ULP reports against `v1.2.1` | 18 gates, 0 differ, each tier |
| 1. The 72 ULP reports against K's | byte-identical (AppleClang 21 against 15) |
| 1. Edge rows against Z | 87,927 rows, 0 path mismatches, 27 of 27 hashes equal, each tier |
| 1. #128, tiers above native, and SSE2 | all refused by `limit_target` |
| 3. #137, flush-to-zero startup | as K and M: never on; new threads do not inherit it; `fesetenv` clears and restores |
| 4. #137, guard timing, n = 1 | default mode 0.3 to 3.9 ns per call; FTZ on 3.0 to 4.0 ns more; batches unchanged |
| K's binaries, gates | 40/40 (v1.3.0) and 37/37 (v1.2.1), reports identical to K's |
| K's binaries, timing | C / K is about 0.82 on every bench but `bench_erf` (1.17 to 1.23) |

At `faceff0`, with #140's Highway change: 46/46 on AVX2, `hwy_headers_tripwire`
and `hwy_headers_order` included, 0 warnings, and all 19 library objects
byte-identical to `e520e35`'s (`ctest-tip-AVX2.txt`). So the results here hold
for that code, and #140 is covered with MacPorts' Highway in `/opt/local`.

## Guard timing (`fp-env-guard/`)

Three alternating rounds, gate 4%, all nine runs gated at the first attempt.
`medians.txt` has every row. One switch around no work costs about 4 ns
(`ftz_startup_quiet.txt`; `ftz_startup.txt` was taken during builds, so use only
its state lines). C has M's compiler version and pays 3 to 4 ns where M pays 42
to 79, so M's cost is not the compiler's.

### Slow mode at n = 3 and n = 7

In the nine runs these cells read 12 to 14 ns high in two of three `after`
processes and in no `before` process. `tail-modes/` repeats them in 20 fresh
processes each:

| | slow at n = 3 and 7 |
|---|---|
| before the guard | 16 of 20 |
| after | 0 of 20 |
| after, FTZ on | 20 of 20 |

So the guard is not the cause: the version without it has the mode, and FTZ
runs read fast at n = 3 in the first set. At equal levels the guard costs 0.3 to
1.5 ns there. Stack position sets the mode (`bench_erf` section below). `tail-modes/summary.txt` counts cells
12% above the minimum, which misses `erfcinv`: its step is 15 ns on 163.

## Own-build passes (`bench/`)

Two full passes and four repeats, gate 2.5%, all gated at the first attempt.
Pass 2 against pass 1: 190 of 194 corvus figures within 5%, the largest step
1.10. `compare.txt` sets the main column beside K's and M's v1.2.0 passes; it
leaves out the inverses' `q_inv` column.

## Same binaries on K and C (`k-binaries/`, `own-builds/`)

K's half: `../2026-12-23-kaby-packaged-binaries/`, which made these binaries
(AppleClang 15, static Highway). C ran them and its own builds of the same two
commits in one sitting, two rounds in alternating order. The bench hashes equal
those K recorded.

| Ratio | Isolates | Median over cells |
|---|---|---|
| `c-over-k-*.txt`: K's binaries, C / K | machine (CPU and OS) | 0.79 to 0.85 per bench; `bench_erf` 1.17 (v1.3.0), 1.23 (v1.2.1) |
| `compiler-*.txt`: on C, C's builds / K's | compiler, and the Highway build | 1.00; `bench_erf` 0.70 |
| `v1.3.0-over-v1.2.1.txt`, each compiler | version | 1.00 |

- Apple's libm moves by the same 0.8, so a clock difference is the likely
  reason. The clock was not measured.
- v1.2.1 to v1.3.0: no array-to-array figure moves more than 8% in both rounds
  with either compiler. One moves in a single round (`betainv` deep-small,
  884 then 1,122 ns).

### `bench_erf` in K's binaries: two speeds, set by the stack

| `erf` batch, ns per element | on K | on C |
|---|---|---|
| K's binaries (v1.3.0, v1.2.1) | 6.4 to 7.4 | 7.8 to 8.4 |
| C's own builds | not run | 5.4 to 5.6 |

Cause found the same day (`stack-position/`): #120's window, reached through
the **stack**. The batch loop keeps its constants in stack slots and reloads
them just after its gathers. When a slot lies at page offset 0x7c0 the load is
delayed, exactly as for a constant in the binary. Where the stack starts depends
on the environment variables and the program's path, so one binary has both
speeds.

`stack_sweep.sh` moved the stack through one page, 136 steps of 32 bytes, by
padding the environment. `predict.py` works out from the machine code which
steps put a slot the loop reads at 0x7c0 (`predict.txt`):

| K's v1.3.0 `bench_erf` on C | steps | slow | median, ns |
|---|---|---|---|
| a slot read after the gathers is at 0x7c0 | 11 | 11 | 7.73 |
| a slot read before them is | 7 | 7 | 6.54 |
| neither | 118 | 2 | 5.45 |

- K's v1.2.1 build: 11 of 11, 7 of 7, 0 of 118.
- C's build has five such slots, none read just after a gather, plus one spill:
  slow at all six, 6.5 to 6.6 ns and 8.2 at the spill. The script lists more
  slots for it, because it also counts the rarely taken branch.
- So a constant in the binary is not needed, which is why K's `bench_span1` was
  slow without one. K's half read fast because its environment put the stack
  elsewhere: inferred, not swept on K.
- `tools/audit/stack_sweep.py` is the portable version, 128 positions, slow ones
  run three times, nothing suspended (`stack-position/portable/`): all 39
  predicted positions over the three builds are slow, and 3 of the other 345.
- The addresses come from a stand-in program and the disassembly, not a debugger.

The slow mode at n = 3 and 7 follows the stack too. `bench_span1` (C's v1.3.0
build) at padding 560 is slow in 4 of 5 processes, at 576 in 1 of 5, and at 544
and 592 in none, for `erf`, `erfinv` and `exp` together (`span1_repeat.txt`).
The start address varies by 16 bytes between processes, hence the mix. Which
load is hit there was not traced.

## The gather window is here too (#120, `bench/gather/`)

`gather_alias2.cpp` reads 11.3 ns, and 14.5 when the load after the gather
touches page offset 0x7c0 to 0x7cf: the same start offsets as K, 0x7b9 to 0x7cf,
at all five table positions and both index widths, and nothing with a plain
load. So it does not depend on K's stepping or microcode (0xF8).
`tools/audit/gather_probe.cpp` scans the whole page and finds no other window
(`gather_probe.txt`).

## Deviations

1. The gates are a share of all threads, and C has twice K's. Hence 4% for
   K's 8%, and 2.5% for K's 5%.
2. User processes were suspended during the timing (list in `environment.txt`);
   K suspended none for the packaged binaries, ran three passes and gated at 8%.
   C's passes of those used 5-second ambient windows, not 10.
3. `run_d.sh` first ran `guard_medians.py` under Python 3.9, which it does not
   support. The medians come from a rerun on the same files under 3.14.
4. `gen_edges.py` ran under Python 3.14.11 with mpmath 1.4.1.

`scripts/` has the scripts for each sitting. Some process names read
`[user-app]`; nothing else is edited.
