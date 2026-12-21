# Audit probes

Probes from the placement, SIMD and threading audit
(`docs/PLACEMENT-SIMD-THREADING-AUDIT.md`), kept so other fleet machines
can repeat #132's checks against Z's results. They are not tests: nothing
here gates, and CI does not build them.

| File | What it does |
|---|---|
| `gen_edges.py` | Writes the IEEE edge-case inputs (87,927 rows) from the repo's hunt families. Deterministic: the same repo gives the same file on every machine. |
| `edge_probe.cpp` | Evaluates every row as a span of one on each tier and holds every other path to those bits: each lane of full vectors and tails, span lengths 1–17, 33 and 1001, shuffled order, in place, and the scalar entry point. Writes `tier, line, bits`. |
| `hash_edges.py` | Hashes the results per tier and function, and compares them with a reference. |
| `z_edge_hashes.txt` | Z's hashes (Zen 4, clang-cl 22.1.3, all 7 x86 tiers, default FP mode, 0 path mismatches), at the commit that added this folder. |
| `conc_probe.cpp`, `fns.h` | Concurrent first calls: resets Highway's chosen target, releases all threads at once, each thread's first call through a different function. Every result must equal the single-threaded bits. |

## Build

From the repo root (Windows: clang-cl from a vcvars64 environment, AGENTS.md):

```sh
cmake -S tools/audit -B build-audit -DCMAKE_BUILD_TYPE=Release
cmake --build build-audit --target edge_probe conc_probe
python tools/audit/gen_edges.py . > edges.txt
```

`--limit=<tier>` runs one tier through the public `corvus::limit_target()`
(#128); its results should equal a build capped to that tier.

## M (NEON): edge rows against Z

```sh
build-audit/edge_probe edges.txt m_neon.tsv --tiers=native
python tools/audit/hash_edges.py edges.txt m_neon.tsv \
    --expect tools/audit/z_edge_hashes.txt --as AVX3_ZEN4
```

`edge_probe` exits non-zero on any path mismatch, and when it evaluated no
row; check that `TOTAL rows evaluated` reads 87927. Expected: every function
equal to Z's AVX3_ZEN4 (an FMA tier, as NEON is). On Z the four FMA tiers
agree on every function; SSE4, SSSE3 and SSE2 differ from them in eight
(beta_p_inv, beta_q_inv, cos, digamma, erf, lgamma, sin, trigamma), all
within their bounds, because a fused multiply-add rounds once. A function that differs
is a finding: send its rows to Z for a row-level diff.

## I (GCC): flags, contraction and TSan

- Configure with GCC 13.3 and keep `compile_commands.json`
  (`-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`): every corvus TU should carry
  `-ffp-contract=off`.
- Consumer flags: a build configured with
  `-DCMAKE_CXX_FLAGS=-ffp-contract=fast` still shows `-ffp-contract=off`
  after it on every corvus TU (corvus's own flags come later and win), and
  its `edge_probe --tiers=all` hashes equal the default build's
  (`hash_edges.py` with `--expect` the other build's printed hashes). Also
  check the default build `--expect tools/audit/z_edge_hashes.txt`: SSE4,
  SSSE3 and SSE2 should equal Z's.
- Contraction A/B: Ivy Bridge has no FMA, so a row diff on its tiers cannot
  see contraction. GCC still compiles the AVX2 and AVX3 code, so count FMA
  instructions there instead: build `corvus` twice, once as is and once
  with `-ffp-contract=off` deleted from `CORVUS_FP_FLAGS` in a scratch
  copy of `CMakeLists.txt`, and count `vfmadd|vfmsub|vfnmadd|vfnmsub` in
  `objdump -d` of `libcorvus.a`. Expected: the default build has fewer;
  its count is the fusions requested in source (`ops::MulAdd`).
- ThreadSanitizer: configure with
  `-DCMAKE_CXX_FLAGS=-fsanitize=thread -DCMAKE_BUILD_TYPE=RelWithDebInfo`
  and run `build-audit/conc_probe 3000`. Expected: no TSan report and exit 0.
