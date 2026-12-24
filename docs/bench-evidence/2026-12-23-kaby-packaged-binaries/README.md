# Kaby Lake: timing of the packaged binaries sent to Coffee Lake

2026-12-23, K (MacBookPro14,3, i7-7820HQ, macOS 13.7.8). One half of a
comparison: C (MacBook Pro 16" 2019, Coffee Lake, macOS 26, AppleClang 21)
runs these same binaries, to separate the CPU's effect from the compiler's.
C's half: `../2026-12-23-coffeelake-v1.3.0/`. Nothing in
PERFORMANCE.md quotes this folder, and it replaces none of K's other records.

## Not the same as K's other timings

| Folder | Code | Highway 1.4.0 | Benches | Use |
|---|---|---|---|---|
| this one | v1.3.0 at `e520e35`, and tag v1.2.1 | built from source, static | all 16 | the reference for C |
| `2026-12-23-kaby-v1.3.0/fp-env-guard/` | v1.3.0 at `fd9c966`, and before the guard | Homebrew, shared | `bench_span1` | #137, the guard's cost |
| `2026-11-26-kaby-v1.2.1/` | v1.2.1 and its `main` baseline | system | `bench_span1` | #110, published |
| `2026-11-01-kaby-v1.2.0/` | v1.2.0 | not recorded | 15 | PERFORMANCE.md §8, published |

Compare C with this folder only. Against the others, the build differs too.

## Setup

- Binaries: `corvus-k-binaries-20261223.zip`, SHA-256
  `362f4dee28a5b03ec4ec620fd2ad0cc5285193ae5f2e78e975efb015cfb6e69a`; each bench's hash is in
  `environment.txt`. Not in the repo. AppleClang 15.0.0, Release,
  `CORVUS_WERROR=ON`, uncapped, `-DCMAKE_DISABLE_FIND_PACKAGE_hwy=ON`, and
  `-DCMAKE_OSX_SYSROOT` set to the default SDK so that Homebrew's headers did
  not replace the fetched ones (#140, not yet fixed at `e520e35`; no object
  used them). All 19 v1.3.0 library objects are byte-identical to a build with
  the #140 fix.
- Gates on K from the unpacked archive, AVX2 asserted (`run_gates.sh.txt`):
  40 of 40 for v1.3.0, 37 of 37 for v1.2.1.
- Timing (`time_binaries.sh.txt`): three passes of each version, alternating,
  `tools/quiet_bench.sh -t AVX2 -m 8`. Screen locked, AC power (battery
  charging), CPU speed limit 100 after every pass, nothing suspended. Every
  start gate read under 6%. `bench_cold` is left out: Windows only.

## Files

`r<N>-<version>/`: raw output and `quiet_bench.log`. `run.log`: the sitting.
`k-spread-*.txt`: spread per bench, and every figure that moved more than 15%.
`v1.3.0-over-v1.2.1.txt`: ratios of medians. `compare.py` makes both:

    python3 compare.py . v1.3.0                       # spread
    python3 compare.py . v1.3.0 <C's folder> v1.3.0   # C / K, below 1: C faster

## Reading it

- Use the medians. `biomesyncd` raised the ambient load to 8 to 15% before
  five of round 3's benches (bessel, lbeta and trig on v1.3.0; lgamma and gamma
  on v1.2.1), and `bench_span1` on v1.3.0 read high in round 3.
- v1.3.0 against v1.2.1: most benches' median ratio is within 2%. Bessel (1.06),
  erf (1.04) and digamma (1.03) are higher, about the size of the spread
  between passes: not a finding from this run.
- C / K on the same binaries is the machine's part, CPU and OS together. The
  `libm` columns are each OS's own library, so compare corvus's ns, not the
  speedup.

Some process names in the logs read `[user-app]`; nothing else is edited.
