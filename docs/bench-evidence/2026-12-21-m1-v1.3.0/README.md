# M1 (NEON), v1.3.0 fleet validation

2026-12-21 to 2026-12-22, Mac Mini M1 (Macmini9,1), macOS 27.3 (26C62),
AppleClang 21.0.0 (clang-2100.5.3.3), Homebrew Highway 1.4.0, CMake 4.5.2,
Ninja 1.13.2. `dev/v1.3.0` at `42e62cd`, Release, `CORVUS_WERROR=ON`, no
source changed.

| Step | Result |
|---|---|
| Gates, `CORVUS_EXPECT_TARGET=NEON` | 44/44, 0 build warnings |
| Criterion 4, ULP reports against `v1.2.1` | 18 gates, 0 differ, exit codes too |
| #132, edge rows against Z | 87,927 rows, 0 path mismatches, 27 of 27 function hashes equal Z's AVX3_ZEN4 |
| #128, target names on NEON | `NEON` accepted, bits equal; `NEON_WITHOUT_AES`, `EMU128`, `SCALAR` refused |
| #137, guard timing | default mode: at most 1.2 ns per call; FTZ on: 42 to 79 ns per call (`fp-env-guard/`) |

- **Gates** (`ctest.txt`, `ctest_named.txt`): `fp_env` ran, 27 functions,
  21,816 rows, 0 failures (exit 77 would be a skip). `edge_paths` 0
  failures, `compiler_floor` all cases pass, `target_limit` 1 accepted
  target, 0 failures.
- **Criterion 4** (`ulp_compare.sh.txt`, `ulp_compare.txt`): tag `v1.2.1`
  (`77bd92b`) from `git archive`, built outside the repo with the same
  options; each tree used its own reference files. The v1.3.0 reports are
  in `ulp-reports/`.
- **Edge rows** (`edge-rows/`): `m_edge_hashes.txt` has M's hashes,
  `hash_compare.txt` the comparison, `edge_native.txt` the probe's output.
- **Target names** (`edge-rows/limit_*.txt`): `edge_probe --limit=<name>`.
  A refusal is exit 2. No lower tier is accepted, so there was no non-FMA
  tier to compare.

## Deviations

1. **`tools/audit` does not configure as its README says with an installed
   Highway** (`edge-rows/build_audit_failed.txt`): `hwy::hwy` is then an
   imported target, visible only in the subdirectory that called
   `find_package`, and `tools/audit/CMakeLists.txt` links it from the parent.
   With the user's approval it was configured with
   `-DCMAKE_FIND_PACKAGE_TARGETS_GLOBAL=ON`
   (`edge-rows/build_audit_with_flag.txt`), which changes the target's
   visibility only. Fixed afterwards: the file now sets it.
2. `gen_edges.py` needs `mpmath`; it ran under an existing venv (Python
   3.15.3, mpmath 1.4.1). The edges file's hash equals Z's.
3. The first timing sitting produced nothing (`fp-env-guard/README.md`).
