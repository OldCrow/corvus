# Kaby Lake (AVX2), v1.3.0 fleet validation

2026-12-23, MacBookPro14,3, i7-7820HQ (4 cores, 8 threads; AVX2, FMA), macOS
13.7.8 (22H730), AppleClang 15.0.0 (clang-1500.1.0.2.5), Homebrew Highway
1.4.0, CMake 4.5.2, Ninja 1.13.2. `dev/v1.3.0` at `fd9c966`, Release,
`CORVUS_WERROR=ON`, no source changed. `AVX2` is the native top tier; SSE4,
SSSE3 and SSE2 are capped builds. The runbook is `tools/audit/README.md`,
"Fleet runbook, v1.3.0: K and I".

| Step | Result |
|---|---|
| 1. Gates, tier asserted, AVX2 / SSE4 / SSSE3 / SSE2 | 44/44 each, 0 warnings, `fp_env` ran |
| 1. Criterion 4, ULP reports against `v1.2.1` | 18 gates, 0 differ, each tier |
| 1. Edge rows against Z | 87,927 rows, 0 path mismatches, 27 of 27 hashes equal, each tier; SSE4 and SSSE3 on a rerun, SSE2 from a capped build (deviations 1 and 2) |
| 1. #128, tiers above native | all refused by `limit_target` |
| 1. #128, a limit in force | **finding:** `hwy::SupportedTargets()` cancels it (below) |
| 3. #137, flush-to-zero startup | never on; new threads do not inherit it |
| 4. #137, guard timing | default mode: 0.7 to 4.7 ns per call at n = 1; FTZ on: 1.7 to 6.8 ns more (`fp-env-guard/`) |

The SSE4, SSSE3 and SSE2 ULP reports are byte-identical to I's (clang 18).
Configure prints the two expected warnings: AppleClang 15 and macOS 13 are
below the supported floors.

## Finding: a Highway query cancels `limit_target` (#128)

After `corvus::limit_target("SSE4")` succeeds, a call to the public
`hwy::SupportedTargets()` from the same process puts dispatch back on the best
tier. `active_target()` then says `AVX2`, and `cos(1)` returns the FMA tiers'
bits. Nothing reports it. `limit-rerun/limit_reset.txt` is the reproduction
and `limit_reset.cpp.txt` its source:

    limit_target(SSE4)=1
      after limit                                  active=SSE4
      again                                        active=SSE4
      SupportedTargets()=0x6000000000005800
      after hwy::SupportedTargets() in the exe     active=AVX2

The value returned honours the limit; the dispatch state does not. corvus's
own calls keep the limit: a refused `limit_target` leaves it in force, and
`target_limit` passes on every tier. Reproduced only here, with Highway 1.4.0
from Homebrew; nothing in it is known to depend on this machine.

`fleet_check.sh` met it because `edge_probe` calls `hwy::SupportedTargets()`
after setting the limit, since `daad9e4`. I's step 1 ran before that change.

The cause is in Highway 1.4.0's `hwy/targets.cc`: `SupportedTargets()` stores
the unmasked targets as the chosen ones and expects its caller to store the
masked set. Ordinary dispatch does, so other Highway code in the process keeps
the limit.

## Finding: threads right after `limit_target` can run at the best tier (#128)

The first call after a limit resolves dispatch, and between those two stores
another thread's call takes the best tier. `limit-rerun/limit_race.txt` (source
`limit_race.cpp.txt`) sets SSE4 with no thread in corvus, then releases the
threads: of 20,000 rounds, 9,035 had a wrong-tier `cos(1)` at 2 threads, 10,455
at 4 and 19,315 at 6. With one `active_target()` call before the release
(`primed=1`), none did.
This run predates the fix, which makes `limit_target` resolve dispatch before
it returns.

## Step 3 (`ftz_startup.txt`, `ftz_startup_quiet.txt`)

| | AppleClang 15 |
|---|---|
| plain program | off |
| `-ffast-math` or `-Ofast`, compile and link | off |
| `-ffast-math`, compile only | off |
| plain program, `-ffast-math` shared library | off |
| new thread | does not inherit |
| `fesetenv(FE_DFL_ENV)`, then `fesetenv(saved)` | clears, restores |

The same answers as M (macOS, AppleClang 21), and the opposite of I (Linux) on
the first and the inheritance question. One switch around no work costs 5.7 ns
over the loop without it (`switch` less `no switch`, k = 0, quiet run).

## Deviations

1. **SSE2 is not a run-time tier here.** AppleClang targets `penryn` on x86-64
   macOS, so Highway's baseline is SSSE3 and an uncapped build compiles no SSE2
   tier; `limit_target("SSE2")` is refused, as corvus.h says for a tier that is
   not compiled in. `fleet_check.sh` expects it to be accepted, which gives two
   of `summary.txt`'s four FAIL lines. The SSE2 rows come from `tools/audit`
   built with the SSE2 cap (`edge-SSE2cap.txt`, `hash-SSE2cap.txt`).
2. **The first SSE4 and SSSE3 edge-row runs evaluated AVX2**, for the reason
   above: `edge-SSE4.txt` reads `tier SSE4: active_target() = AVX2`, and all 27
   hashes equal Z's AVX2. These are the other two FAIL lines. The rerun
   (`limit-rerun/`) used `edge_probe.cpp` from `8897bba`, before `daad9e4`,
   against the same library: both tiers stay in force and pass.
3. `gen_edges.py` ran under an existing venv (Python 3.15.3, mpmath 1.4.1). The
   edges file's hash equals Z's.
4. `summary.txt` therefore ends in `SOME FAILED`; it is kept as printed.

`unattended.sh.txt` and `quiet.sh.txt` are the scripts for the two sittings,
with their logs beside them. Some process names in the timing logs read
`[user-app]`; nothing else is edited.

A second K timing from the same day, `../2026-12-23-kaby-packaged-binaries/`,
is a different build (static Highway) and the reference for Coffee Lake; it is
not part of this validation.
