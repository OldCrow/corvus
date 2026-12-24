# AVX3_SPR and AVX10_2 under Intel SDE, v1.3.0 (#132)

2026-12-23, on Z (Ryzen 7 7445HS, Windows 11), Intel SDE 10.17.0 (kit SHA-512
as Intel publishes it, programs signed by Intel). clang-cl 23.1.7, Release,
`CORVUS_WERROR=ON`, Highway 1.4.0, uncapped build, library sources as at
`878a53d`. `sde -spr` selects `AVX3_SPR`, `sde -dmr` selects `AVX10_2`.

**Emulation: this shows correct results, not native-silicon validation, and
says nothing about speed.**

| Check | AVX3_SPR | AVX10_2 |
|---|---|---|
| corvus test programs, tier asserted (`suite.txt`) | 39 of 39 | 39 of 39 |
| 18 ULP reports against AVX3_ZEN4 | identical | identical |
| Edge rows, all paths (`edges.txt`) | 87,927 rows, 0 path mismatches | the same |
| Edge-row hashes against Z's AVX3_ZEN4 | 27 of 27 equal | 27 of 27 equal |
| `target_limit`, threaded case | 0 wrong rounds | 0 wrong rounds |

- The other 5 of the 44 tests check scripts, build guards and docs; they do not
  depend on the CPU and were not emulated.
- Five stored December reports (bessel, exp, lbeta, log, trig) carry one blank
  line more than these. A fresh native run of the same binaries is identical.
- `masked_const` prints timings; under SDE they mean nothing.

Why it matters: Highway 1.4.0 compiles `AVX10_2` from Clang 23 or GCC 15.2 on
(`HWY_BROKEN_AVX10_2`), so a build with clang-cl 22 has no such tier and one
with 23 ships it. The tier converts double to int64 with the saturating
`vcvttpd2qqs`, which other tiers do not use.

`sde_suite.py.txt` and `sde_edges.py.txt` are the scripts; both take the
scratch folder that holds `edges.txt` from `gen_edges.py`.
