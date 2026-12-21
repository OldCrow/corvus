# Zen 4, v1.3.0: ULP reports against v1.2.1 (closing criterion 4)

2026-12-21, Asus TUF A16 (Ryzen 7 7445HS, Windows 11), clang-cl 22.1.3,
Release, `CORVUS_WERROR=ON`, Highway 1.4.0.

The tag `v1.2.1` (`git archive`) and `dev/v1.3.0` (the scalar entry
points, run-time target limit and build notices, no kernel change) were
built at the same seven tiers: AVX3_ZEN4 native and the AVX3_DL, AVX3,
AVX2, SSE4, SSSE3 and SSE2 caps (`CORVUS_DISABLED_TARGETS`, values in
`compare_v121.ps1.txt`). Every gate that prints a ULP report (the 18 in
`tools/sweep_tiers.ps1` that take reference data) ran on both trees under
`CORVUS_EXPECT_TARGET=<tier>`, each with its own tree's reference files;
outputs were compared as text, exit codes too.

Result: 7 tiers x 18 gates, 0 differ. The v1.3.0 reports are in
`ulp-reports/<tier>-<gate>.txt` (`native` is AVX3_ZEN4).

```
native (AVX3_ZEN4): 18 gates, 0 differ
criterion 4: v1.2.1 vs dev/v1.3.0 ULP reports, Z, 2026-12-21T13:24:07
AVX3_DL (AVX3_DL): 18 gates, 0 differ
AVX3 (AVX3): 18 gates, 0 differ
AVX2 (AVX2): 18 gates, 0 differ
SSE4 (SSE4): 18 gates, 0 differ
SSSE3 (SSSE3): 18 gates, 0 differ
SSE2 (SSE2): 18 gates, 0 differ
end 2026-12-21T13:37:11
```

Not timing: no performance claim rests on this folder.
