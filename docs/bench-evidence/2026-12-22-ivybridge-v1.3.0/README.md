# Ivy Bridge (SSE4), v1.3.0 fleet validation

2026-12-22 to 2026-12-23, MacBook Pro 9,1 (2012), i7-3820QM (4 cores, 8
threads; AVX, no AVX2, no FMA), Linux Mint 22.3, kernel 7.0.0-56, glibc 2.39,
Ubuntu clang 18.1.3 and GCC 13.3.0, Highway 1.4.0 (fetched), CMake 4.4.4,
Ninja 1.11.1. `dev/v1.3.0` at `2ea73e5`, Release, `CORVUS_WERROR=ON`. `SSE4`
is the native top tier; SSSE3 and SSE2 are capped builds. The runbook is
`tools/audit/README.md`, "Fleet runbook, v1.3.0: K and I".

| Step | clang 18 (`clang/`) | GCC 13 (`gcc/`) |
|---|---|---|
| 1. Gates, tier asserted, SSE4 / SSSE3 / SSE2 | 44/44 each, 0 warnings, `fp_env` ran | the same |
| 1. Criterion 4, ULP reports against `v1.2.1` | 18 gates, 0 differ, each tier | the same |
| 1. Edge rows against Z | 87,927 rows, 0 path mismatches, 27 of 27 hashes equal, each tier | the same |
| 1. #128, tiers above native | all refused by `limit_target` | the same |
| 1. The two compilers' ULP reports | identical (`ulp-diff-clang-vs-gcc.txt` is empty) | |
| 2. #132, flags, contraction, TSan | not owed | pass, after two fixes to the probe steps (below) |
| 3. #137, flush-to-zero startup | done | done |
| 4. #137, guard timing | default mode: 0.4 to 4.2 ns per one-value call; FTZ on: 2.6 to 7.2 ns more (`clang/fp-env-guard/`) | not owed |

## `target_limit` re-run (`target-limit/`)

2026-12-23, at `e520e35`: `limit_target()` now resolves dispatch before it
returns (`92af9d8`, #128). Step 1's build trees, rebuilt with both compilers
at SSE4, SSSE3 and SSE2: 44/44 each, 0 warnings. The threaded case of
`target_limit` reads 0 wrong rounds, after a limit and after a refusal, on
the SSE4 build (limits SSSE3 and SSE2) and the SSSE3 build (limit SSE2). The
SSE2 build has no lower tier, so the case does not run there. The results
above predate the fix; it changes no kernel, so they were not repeated.
`run.sh.txt` is the script.

## Highway headers, #140 (`highway-headers/`)

2026-12-23, at `11aa608` (includes `e33ecb7`): step 1's clang 18 SSE4 tree,
rebuilt with the fetched Highway 1.4.0. 46/46, among them
`hwy_headers_tripwire` and `hwy_headers_order`, and 0 compiler warnings; the
2 that `summary.txt` counts are two lines of one CMake deprecation notice in
Highway's own `CMakeLists.txt`. All 19 library objects were rebuilt and are
byte-identical to `e520e35`'s (`objects-*.txt`). `run.sh.txt` is the script.

## Step 2 (`gcc/gcc-checks/`)

- **Flags** (`compile_commands-*.json`): all 19 corvus TUs carry
  `-ffp-contract=off`. With a consumer's
  `-DCMAKE_CXX_FLAGS=-ffp-contract=fast` they carry `fast`, then `off`: the
  last one wins.
- **Edge rows** (`edge-rows-rerun.txt`): the default and the `fast` build
  agree with each other and with Z on SSE4, SSSE3 and SSE2, 81 of 81 groups.
- **Contraction**: 28,812 FMA instructions in `libcorvus.a` in the default
  and the `fast` build; 37,283 with the flag deleted
  (`contraction-ab.diff`).
- **ThreadSanitizer** (`tsan-conc-noaslr.txt`): `conc_probe 3000`, 8 threads,
  648,000 calls, 0 reports, 0 mismatches. A deliberate race built the same
  way is reported.

## Step 3 (`clang/ftz_startup.txt`, `clang/ftz_startup_quiet.txt`)

| | clang 18 | GCC 13 |
|---|---|---|
| plain program | off | off |
| `-ffast-math` or `-Ofast`, compile and link | **on** (0x8040) | **on** (0x8040) |
| `-ffast-math`, compile only | off | off |
| plain program, `-ffast-math` shared library | **on** | off |
| new thread | inherits | inherits |
| `fesetenv(FE_DFL_ENV)`, then `fesetenv(saved)` | clears, restores | clears, restores |

The link step decides: it adds `crtfastmath.o`. Clang 18 adds it to a shared
library too, GCC 13 does not (`-###`). One switch around no work costs 10 to
11 ns over the loop without it (`switch` less `no switch`, k = 0, both
compilers, quiet run). The quiet file is step 4's repeat of the cost table.

## Deviations

1. **`edge_probe --tiers=all` died on SIGILL** (`gcc/gcc-checks/summary.txt`,
   the first run). It set each tier through Highway's test hook, which
   replaces CPU detection, and so ran AVX-512 code. Fixed in `daad9e4`:
   tiers the CPU lacks are skipped. The rerun used one process per function,
   8 at a time (`rows.sh.txt`); rows, tiers and paths are the same.
2. **The TSan probe stopped before `main`** ("unexpected memory mapping",
   exit 66, `tsan-conc.txt`): GCC 13's runtime rejects this kernel's address
   randomization. It ran under `setarch -R`, now in the README (`daad9e4`).
3. Step 4 has a second sitting, pinned and warmed
   (`clang/fp-env-guard/README.md`).
4. Step 1's results come from `2ea73e5`. `daad9e4` changes no library or test
   source.

`step2.sh.txt` and `step4.sh.txt` are the scripts for steps 2 and 4. Six
process names in the timing logs read `[user-app]`; nothing else is edited.
