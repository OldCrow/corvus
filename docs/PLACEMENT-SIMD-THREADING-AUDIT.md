# corvus — IEEE edge, placement, SIMD and threading audit

**Status: COMPLETE for machine Z; three machines and three compilers not
reached (§6).** Brief: `docs/AUDIT-BRIEF-PLACEMENT-SIMD-THREADING.md`.

| | |
|---|---|
| tree | `00f1ca2` (tag `v1.2.1` plus the unreleased dependency floors) |
| machine | Z: Ryzen 7 7445HS (Zen 4), Windows 11, 12 logical CPUs, 16 GB |
| compiler | clang-cl 23.1.7, Release, preset `windows-clang-cl` |
| Highway | 1.4.0 (fetched) |
| tiers run | AVX3_ZEN4, AVX3_DL, AVX3, AVX2, SSE4, SSSE3, SSE2 — each as a capped build and by run-time selection |
| NEON | M (Apple M1, AppleClang), run separately: `docs/NEON-AUDIT.md` on branch `claude/audit-neon-336e11` (`f3884b6`); merged here in §3.5–§3.6 |
| dates | 2026-12-20 and 21 |

Every claim is marked **CONFIRMED** (a probe, object or test run, named) or
**INFERRED** (read from source or documents, not run). No timing was run:
the brief reserves timing for a quiet sitting, so every speed effect below is
INFERRED and §5 lists the probes that would settle it.

Probe sources and logs, written `S\` below, were made in a session scratch
folder and copied (all but the mutation tree `S\mut`) to the git-ignored
`build-audit-evidence\` in the audit worktree
(`.claude\worktrees\corvus-audit-fable-aa80dd`). The code needed to rebuild
each probe is inline here.

---

## 1. Summary

**Is every public function IEEE-correct on every edge case, on every target
and at every size?** On the seven x86 tiers Z can run: yes, against the
contract `include/corvus/corvus.h` states. 87,927 edge rows (all 27 span
functions and the 8 scalar entry points) gave the same bits on every path —
span of one, every lane, every tail position, in place, lengths 1 to 17, 33
and 1001 — on every tier, and every special value, domain error and NaN
payload matched the header. No finite-argument row broke a documented
accuracy bound under an mpmath oracle, with partial oracle coverage of the
two beta inverses (§3.3). NEON agrees: M's own edge probe, built on Z
for five tiers and diffed line by line against M's NEON dump (16,969
tuples, NaN inputs included), is bit-identical to NEON on AVX3_ZEN4 and
AVX2; SSE4, SSSE3 and SSE2 differ from it on 4 lines, `cos` and `sin` by
1 ulp, which is the non-FMA difference ACCURACY.md records (§3.5). M's NEON
audit found no wrong result, race or contraction (§3.6). Three things sit
outside that answer:

- corvus documents no floating-point environment. Under a directed rounding
  mode `cos` and `sin` lose nine digits on SSSE3 and SSE2, and status flags
  depend on span length and tier (F5).
- A signalling NaN is returned unquieted. That is a documented deviation,
  but documented only in `docs/ACCURACY.md` (F8).
- AVX3_SPR, AVX10_2, the NEON_BF16 slice, an mpmath oracle sweep on
  NEON, and GCC and MSVC builds were not run (§6).

**Does corvus's library, build or bench harness need changing?** No
correctness fix is required in the library. Changes recommended, in order:

- Bench harness: control and record buffer placement, pin the thread, make
  the tier assertion mandatory (F1, F9).
- Library API: a public run-time tier cap, so a capped consumer build caps
  corvus too (F2; libstats S11).
- Tests: one edge-and-path guard (§3.4). The suite today cannot see an
  out-of-bounds read in the tail and passes 41 of 41 with one seeded (F3).
- Tools: `tools/hunt` labels tiers by build-directory name and its probe
  asserts nothing (F4).
- Build: announce a consumer's global ISA flag (F6); say so when a system
  Highway other than the pinned version is picked up (F10).
- Documents: FP environment (F5), signalling NaN (F8).

**Do any recorded claims need re-measuring?** `docs/ACCURACY.md`: none.
The tier-reproducibility statement (FMA tiers agree bit for bit; the three
non-FMA tiers agree with each other) held on 87,927 edge rows and 5.4 million
random rows (§4, item 9). `docs/PERFORMANCE.md`: nothing is shown wrong, and
nothing can be shown right without timing. Four groups of figures were taken
under placement the harness did not control and should be re-read with the §5
probes before they are quoted to libstats or libhmm: the §5 two-speed bands,
the `bench_erf` and `bench_erfc` rows at n ≥ 100,000 on Z, the Kaby Lake A/B
rows (§12.1, §13.1), and the M1 rows.

---

## 2. Findings, most severe first

No finding is a wrong result under the documented contract in the default
floating-point environment.

### F1. The bench harness does not control where buffers, code or the thread sit — Medium

- **Where.** `tests/bench_erf.cpp:51`, `tests/bench_digamma.cpp:113` and the
  other benches (133 `std::vector<double>` sites in `tests/bench_*.cpp`);
  `tools/quiet_bench.ps1:197`, `tools/quiet_bench.sh:79` (the bench runs
  with no affinity, priority or core-class control); `CMakeLists.txt` (no
  alignment option; the artefact is a static library).
- **Mechanism.** (a) Input and output come from `std::vector`, so their
  alignment and their distance modulo 4096 are the allocator's choice.
  (b) The library is static: each executable's link decides where every
  kernel and every constant lands. (c) Nothing pins the bench thread.
- **Evidence, CONFIRMED (addresses only, no timing).**
  - `S\delta_probe.exe`, 8 fresh processes on Z, bench-shaped allocations:

    | n | in mod 64 | (out − in) mod 4096 |
    |---|---|---|
    | 1,000 and 4,001 | 0 | 3392 |
    | 10,000 | 0 | 2240 in 7 processes, 2208 in 1 |
    | 100,000 and 1,000,000 | 32 | 0 |

    So on Z the two largest sizes of `bench_erf` and `bench_erfc` run every
    64-byte load and store across a cache-line boundary and the smaller
    sizes run none; the size column mixes cache size with alignment. The
    distance is not constant between processes.
  - Orchestrator re-run, 5 processes started from a different parent shell:
    n = 1,000 gave distance 3968 (not 3392) every time, and `in mod 64` at
    n ≤ 10,000 alternated between 0 and 32 from one process to the next;
    n ≥ 100,000 matched the table. Placement depends on the launching
    environment as well as the allocator, so the table above is one
    environment's sample, not Z's constant.
  - `S\lay1.map` against `S\lay2.map`: the same `corvus.lib` linked into two
    programs puts `ErfImpl@N_AVX3_ZEN4` at `…1960` (32 mod 64) in one and
    `…7280` (0 mod 64) in the other, and `kErfTable` at page offset `0x3c0`
    against `0x240`.
  - No `affinity`, `taskset`, `priority` or `taskpolicy` in either script
    (grep).
- **Effect, INFERRED.** Line-split vector access, 4 KiB aliasing between
  the store stream and the load stream, loop alignment (and on Kaby Lake the
  jump-on-32-byte-boundary microcode penalty) and SMT-sibling load can each
  move a kernel by as much as the differences PERFORMANCE.md reports in
  places. Z's observed distances (3392, 2240, 0) are outside the window
  where the next load overlaps the last store, so 4 KiB aliasing is unlikely
  in Z's recorded runs; macOS and glibc allocators were not sampled.
- **Tiers and OSes.** All. Core-class mixing applies to M (4 P and 4 E
  cores) and to Z: the libstats audit measured two of Z's six cores
  (Windows scheduling class 1, cores 0 and 4) 1.4–1.5× faster than the
  other four, and an unpinned timing thread moving between them
  (orchestrator correction; the auditor first recorded Z as homogeneous).
  K and I have one core class.
- **Should a span entry defend itself against 4 KiB aliasing?** No. It
  would need a copy or a peel on every call, and corvus allows exact
  aliasing by contract. Document it for callers once T1 has measured it.
- **Change.** Bench. Allocate page-aligned, place `in` and `out` at chosen
  offsets, print both offsets and the kernel's address modulo 64 beside
  every figure, pin the thread where the OS allows, and add an offset sweep
  (§5 T1).
- **Invalidates.** Nothing proven. Candidates: PERFORMANCE.md §5 (its own
  text names buffer placement as the suspect), the n ≥ 100,000 rows of §3 on
  Z, §12.1 and §13.1 (Kaby Lake A/B from two build trees: two layouts),
  §8.2 and §11 M1 rows.
- **Probe.**
  ```cpp
  // S\delta_probe.cpp — run in several fresh processes
  for (size_t n : {1000u, 4001u, 10000u, 100000u, 1000000u}) {
    std::vector<double> in(n), out(n);
    std::printf("n=%zu:in%%64=%u,delta=%u  ", n, (unsigned)((uintptr_t)in.data() & 63),
                (unsigned)(((uintptr_t)out.data() - (uintptr_t)in.data()) & 4095));
  }
  ```
  Layout: `clang-cl /O2 /MD /EHsc /std:c++20 /I include lay1.cpp
  build-audit-clangcl\corvus.lib build-audit-clangcl\_deps\highway-build\hwy.lib
  /link /MAP:lay1.map`, then search the map for `ErfImpl@N_AVX3_ZEN4`
  (`lay1.cpp` calls `erf`; `lay2.cpp` calls `erf`, `lgamma`, `beta_p_inv`).

### F2. corvus has no public run-time tier cap — Medium

- **Where.** `include/corvus/corvus.h:58` (`active_target()` is the only
  dispatch entry); `CMakeLists.txt:64-67, 348` (the cap is a compile-time
  definition, PRIVATE to the library).
- **Mechanism.** A consumer that caps its own tier (libstats
  `LIBSTATS_MAX_SIMD_TIER`, its finding S11) still runs corvus at the CPU's
  best tier. The only ways down are a second corvus build or Highway's own
  API, and the public header exposes no Highway.
- **Evidence, CONFIRMED.**
  - Run-time selection equals a capped build bit for bit: all 87,927 edge
    rows on each of SSE2, SSSE3, SSE4, AVX2, AVX3, AVX3_DL
    (`S\res_cap_<tier>.tsv` against `S\res\*.tsv`, 0 differences).
  - `hwy::DisableTargets` works after dispatch has resolved
    (`S\xtier_probe.log`): `before cap: AVX3_ZEN4`, after
    `DisableTargets(AVX-512 targets)`: `AVX2`, after `DisableTargets(0)`:
    `AVX3_ZEN4`.
  - Highway's choice matches CPUID and XGETBV read directly
    (`S\cpuid_probe.log`: `gates agree with CPUID/XGETBV`, XCR0 = 0xe7).
    Each target's run-time gate in `hwy/targets.cc` covers every extension
    its compile attribute enables (`hwy/ops/set_macros-inl.h`); the libstats
    S6 defect (a gate on fewer features than the objects use) is absent.
- **Should consumers cap at run time?** Yes. It is bit-identical to a capped
  build, needs one library, and is the only cap that reaches corvus from a
  consumer's own build.
- **Change.** Library (API addition) and docs. Add, for example,
  `corvus::set_max_target(const char*)` forwarding to `hwy::DisableTargets`,
  and say in USER-GUIDE.md that a capped consumer must call it. Until then
  libstats can call `hwy::DisableTargets` itself.
- **Invalidates.** Nothing in corvus. In libstats: every capped capture
  whose cost is in corvus.
- **Probe.**
  ```cpp
  double x = 0.5, r;
  corvus::erf({&x, 1}, {&r, 1});                       // resolves dispatch
  hwy::DisableTargets(HWY_AVX10_2 | HWY_AVX3_SPR | HWY_AVX3_ZEN4 | HWY_AVX3_DL | HWY_AVX3);
  std::puts(corvus::active_target());                   // AVX2 on Z
  ```

### F3. The suite cannot see an out-of-bounds read, and compares NaN bits across paths loosely — Low

- **Where.** `tests/test_span1.cpp:32-33` (`SameBits` returns true for any
  two NaNs), `:48` (lengths 2 to 9 only); the family smoke tests.
- **Evidence, CONFIRMED by seeded defects** in a scratch copy
  (`S\mut`, `S\mutate.py`; suite run tier-asserted at AVX3_ZEN4):

  | seeded defect in `src/driver-inl.h` | existing suite | proposed guard (§3.4) |
  |---|---|---|
  | M2: `LoadTail` reads `p[m]`, one element past the span | **41 of 41 pass** (40 in the full run, `claims_check` on a re-run; appendix) | fails, access violation `0xC0000005` |
  | M3: a tail of 2 or more elements returns canonical NaNs | fails only `exp` and `log` | fails, 766,932 mismatches |
  | M1: `DriveUnary` span of one returns a canonical NaN | fails 9 of the 10 unary suites; `trig` passes | fails, 738 mismatches |

  No test feeds a signalling NaN, sets a rounding mode or reads a status
  flag (grep of `tests/`).
- **Change.** Tests: add §3.4 to the four gating lists.
- **Invalidates.** Nothing; the clean tree passes the guard.

### F4. The hunt harness labels tiers by directory name — Low

- **Where.** `tools/hunt/core.py:43-47` (`"SSE4": "build-guards-sse4"` and
  so on), `:125-135`; `tests/hunt_probe.cpp` (no `active_target()`, no
  `CORVUS_EXPECT_TARGET`).
- **Mechanism.** A hunt reports "tiers agree" from three directories it
  trusts to be capped. A stale or uncapped directory gives the top tier
  three times, and agreement is then guaranteed.
- **Evidence, CONFIRMED.**
  `printf 'erf 0.5\n' | CORVUS_EXPECT_TARGET=AVX2 build-audit-cap-sse2/tests/hunt_probe.exe`
  prints a result and exits 0 on an SSE2-capped build.
- **Change.** Tools: `hunt_probe` calls `ReportAndCheckTarget()` (to
  stderr), and `core.evaluate` sets `CORVUS_EXPECT_TARGET` to the tier
  label. Every other test and bench already asserts (55 of 57 files in
  `tests/`; the other is `fp_guard_probe.cpp`, compile-only).
- **Invalidates.** Past hunt reports are tier-attributed on trust
  (INFERRED; the hunt's directories were not available to check).

### F5. No floating-point environment is documented; two behaviours depend on it — Low

- **Where.** `include/corvus/corvus.h`, `docs/USER-GUIDE.md` (no statement;
  grep for rounding, fenv, flag, DAZ). `src/ops-inl.h:221-222` and
  `src/trig-inl.h:100` for (a).
- **(a) Rounding mode, CONFIRMED.** On SSSE3 and SSE2 Highway's `Round` is
  `(v + 2^52) − 2^52` and its comment assumes round-to-nearest
  (`hwy/ops/x86_128-inl.h:12290-12304`). Under a directed mode the quadrant
  index is a floor or a ceiling, and the reduced argument leaves the
  polynomial's interval. ULP distance from the round-to-nearest result,
  worst of RD, RU, RZ (`S\repro_fp.log`, `S\fpenv.log`):

  | tier | cos(2) | sin(0.5) | sin(1e5) | worst of 4,099 random in [−100, 100] |
  |---|---|---|---|---|
  | SSE2, SSSE3 | 900 | 223 | 2,321,310 | 1,805,369,269 (cos), 224,383,224 (sin) |
  | SSE4 and above | 1 | 1 | 1 | 1 |

  Every other function stays within 2 ULP of its round-to-nearest result on
  every tier in the same sample; `exp`, `erf` and `lgamma` also call `Round`
  and tolerate the off-by-one index.
- **(b) Status flags, CONFIRMED.** On in-domain inputs `erfcinv` raises
  `FE_INVALID` for 16 of 121 spans of two and for no span of one, on every
  tier (first case `{1e-300, 0.5}`). `gamma_p`, `gamma_q`, `beta_p`,
  `beta_q` raise underflow in a batch and not alone; the four inverses raise
  invalid in a batch; which flags appear differs between AVX-512, AVX2 and
  SSE tiers for `beta_p_inv` and `beta_q_inv`. Mechanism INFERRED: lanes
  outside a region still run its arithmetic
  (`docs/NUMERICAL-DOCTRINE.md:132`). A consumer with traps unmasked would
  trap on valid input.
- **(c) DAZ and FTZ, CONFIRMED.** No result changed on 4,099 benign inputs
  per function, any tier. Subnormal inputs under DAZ were not swept.
- **Change.** Docs: state in `corvus.h` that results hold in the default
  environment (round-to-nearest, exceptions masked), that flags are
  unspecified and that corvus neither reads nor restores the environment.
  Library, optional: a mode-independent `ops::Round` on the two pre-SSE4.1
  targets.
- **Invalidates.** Nothing: ACCURACY.md's bounds are round-to-nearest
  measurements.
- **Probe** (`S\repro_fp.cpp`, tier chosen with
  `hwy::SetSupportedTargetsForTest(HWY_SSE2)`):
  ```cpp
  double x = 1e5, rn, rd;
  _mm_setcsr(0x1f80);          corvus::sin({&x, 1}, {&rn, 1});
  _mm_setcsr(0x1f80 | 0x2000); corvus::sin({&x, 1}, {&rd, 1});   // round down
  _mm_setcsr(0x1f80);          // rn and rd differ by 2,321,310 ULP on SSE2
  double in[2] = {1e-300, 0.5}, out[2];
  corvus::erfcinv(in, out);    // _mm_getcsr() & 1 is now set; not for either alone
  ```

### F6. A consumer's global ISA flag re-encodes the SSE tiers — Low

- **Where.** `CMakeLists.txt` (no check of `CMAKE_CXX_FLAGS`);
  `docs/ENVIRONMENT.md:107-112` covers `/arch:` for contraction only.
- **Mechanism.** Highway's per-target attributes add features to the
  command line's baseline and never remove them. With `/arch:AVX2` in
  `CMAKE_CXX_FLAGS` (what a consumer who adds corvus by `FetchContent`
  passes down) the SSE2 target is not compiled, and the functions named
  SSE4 and SSSE3 are VEX-encoded.
- **Evidence, CONFIRMED.** `build-audit-arch-avx2`: `llvm-nm` shows no
  `N_SSE2` symbols; in `erf.cpp.obj` 478 of 604 SSE4 instructions and 519
  of 647 SSSE3 instructions are VEX (none in the normal build). Results are
  unchanged: 0 of 527,562 rows differ from the normal build on the six
  remaining tiers (`S\res_arch_avx2.tsv`). Non-dispatched code (public
  wrappers, `target.cpp`) holds no vector instruction in either build.
- **Effect.** `active_target()` says `SSE4` for code a CPU without AVX
  cannot run, and a timing taken in such a build under the `SSE4` label is
  not an SSE4 figure. A consumer that builds with `/arch:AVX2` has already
  given up older CPUs, so the fault itself is theirs to accept.
- **Change.** Build: a configure-time notice beside `ToolchainGuard.cmake`
  when the flags carry `/arch:`, `-march` or `-m<isa>`. Docs: one line in
  USER-GUIDE.md.
- **Probe.**
  `cmake --preset windows-clang-cl -B build-audit-arch-avx2 "-DCMAKE_CXX_FLAGS=/DWIN32 /D_WINDOWS /EHsc /arch:AVX2"`,
  build `corvus`, then `llvm-nm --defined-only corvus.lib` and
  `llvm-objdump -d` on `erf.cpp.obj`.

### F7. Kernel state is updated through masked stores — Low (speed, INFERRED)

- **Where.** `BetaInvConsider` (`src/betainv-inl.h:1284`, 6 sites),
  `BetaInvSeedS2` (`:1248`, 6), `BetaInvVec` (`:1331`, 1),
  `GammaInvSeedS2` (`src/gammainv-inl.h:348`, 1), `BetaR4Tiny`
  (`src/beta-inl.h:1428`, 1), `GammaSmallQ` (`src/gamma-inl.h:384`, 1),
  `TrigammaVec` (`src/trigamma-inl.h:475`, 2).
- **Mechanism.** Where a kernel blends a new value into a struct member or
  a by-reference result, clang folds blend and store into `vmaskmovpd`
  (AVX2) or `vmovapd … {%k}` (AVX-512). A masked store does not forward to
  the load that follows it, and `vmaskmovpd` to memory is microcoded on AMD
  cores before Zen 4.
- **Evidence, CONFIRMED in objects.** `S\masked_census.txt`
  (`llvm-objdump -d` of the Release objects): 24 masked stores in each of
  the AVX2 and AVX-512 targets, none in the SSE targets; every destination
  is the stack or an internal pointer. **No masked load or store touches
  caller memory on any target**: the driver loads and stores full vectors,
  and the tail goes through scalar loads and a stack buffer
  (`src/driver-inl.h:103-131`). The same census counts 1,850 masked loads of
  constants per AVX-512 target before the linker folds duplicates; PLAN.md
  already tracks those.
- **Change.** Library, after §5 T5 shows a cost: blend in registers and
  store whole vectors.
- **Invalidates.** Nothing.

### F8. The signalling-NaN deviation is documented only in ACCURACY.md — Info

- **Where.** `docs/ACCURACY.md:1781-1786`; `include/corvus/corvus.h` says
  only "NaN propagates (payload preserved)"; selects such as
  `src/beta-inl.h:2261-2263`.
- **Evidence, CONFIRMED** (`S\repro_fp.log`): 38 of 40 argument positions
  return the signalling NaN `0x7ff0000000000003` unchanged on every tier;
  the two that quiet it are `lbeta`'s, as documented. `FE_INVALID` **is**
  raised on each, though the ACCURACY.md sentence reads as if it were not.
- **Change.** Docs: move the sentence to the header's common contract and
  correct the flag wording. Tests: §3.4 asserts the bits.

### F9. The tier assertion is optional where figures are recorded — Info

- **Where.** `tools/quiet_bench.ps1:176` and `.sh:74` (unset means report
  only; the PowerShell script warns); `tests/expect_target.h:13`.
- **Evidence, CONFIRMED.** Every result file under `docs/bench-evidence/`
  prints `corvus active SIMD target:`, so every figure is attributed. Six
  directories hold no line showing the assertion was armed
  (`2026-08-30-kaby-quiet`, `2026-10-30-kaby-c1-ab`, `-kaby-c3-ab`,
  `2026-10-31-m1-c1-ab`, `-m1-c3-ab`, `2026-11-26-zen4-v1.2.1`); their
  printed targets are the expected ones. Per-tier figures from capped
  builds are `2026-11-26-kaby-v1.2.1` (SSE4, SSSE3) and
  `2026-11-27-ivybridge-v1.2.1` (SSE2); PERFORMANCE.md §15 says so.
- **Change.** Bench: make `-ExpectTarget` / `-t` required, and write the
  value into the log header on both platforms.

### F10. A system Highway newer than the pin is accepted silently — Info

- **Where.** `cmake/FindOrFetchHighway.cmake:14-18` (`find_package(hwy 1.4
  CONFIG QUIET)`, then a STATUS line).
- **Mechanism, INFERRED.** AGENTS.md ties every accuracy bound to the
  pinned backend. An installed Highway above 1.4.0 is used with no notice
  that the bounds were measured on 1.4.0; `Round` (F5) and the contrib
  `Exp` are Highway code inside corvus kernels.
- **Change.** Build: a WARNING when `hwy_VERSION` differs from the pin, or
  an upper bound.

---

## 3. Part 1 — IEEE edges

### 3.1 What the existing tests cover

Read from the tests and from the three seeded defects (F3). "Smoke" is the
family's `tests/test_*_smoke.cpp` or `tests/test_<family>.cpp`. All run
tier-asserted in CI and in `tools/sweep_tiers.ps1`.

| functions | exact specials | NaN payload, span of one | NaN payload, tail ≥ 2 | signalling NaN | lane and tail identity | in place | out of bounds | FP environment |
|---|---|---|---|---|---|---|---|---|
| erf | smoke | yes (M1) | no (M3) | no | span1: lengths 1–9, NaNs compared as equal | smoke | no | no |
| erfc | smoke | yes | no | no | same | smoke | no | no |
| lgamma | smoke | yes | no | no | same | smoke | no | no |
| erfinv, erfcinv | smoke | yes | no | no | same | smoke | no | no |
| digamma | smoke | yes | no | no | same | not found | no | no |
| trigamma | smoke | yes | no | no | same | not found | no | no |
| i0, i1, i0e, i1e | smoke | yes | no | no | same | not found | no | no |
| exp, expm1 | smoke | yes | **yes** | no | same | smoke | no | no |
| log, log1p, log1pmx | smoke | yes | **yes** | no | same | smoke | no | no |
| cos, sin | smoke | **no** (M1 passes) | no | no | same | smoke | no | no |
| gamma_p, gamma_q | smoke | asserted in smoke, not mutated | no | no | same | smoke | no | no |
| gamma_p_inv, gamma_q_inv | smoke | asserted, not mutated | no | no | same | not found | no | no |
| lbeta | smoke (quiet NaN) | n/a | n/a | no | same | not found | no | no |
| beta_p, beta_q | smoke | asserted, not mutated | no | no | same | smoke | no | no |
| beta_p_inv, beta_q_inv | smoke | asserted, not mutated | no | no | same | not found | no | no |

"Not found" is a keyword survey (INFERRED); the M1 and M3 columns are
CONFIRMED by which suites failed. M1 touched the unary driver only. The
"exact specials" column was not re-audited line by line: §3.2 checked the
specials themselves.

### 3.2 Probe: every path, every tier, exact bits — CONFIRMED clean

`S\gen_edges.py` writes 87,927 rows: for each function ±0, subnormals,
`DBL_MIN`, `DBL_MAX`, ±inf, powers of two at thresholds, every seam the hunt
families register with its neighbours to ±2 ulp, poles, overflow and
underflow thresholds, multiples of π, and five NaNs (quiet with payload,
negative quiet with payload, two signalling). Multi-argument functions take
cross products (18,816 rows per beta function), with NaN payloads tagged by
argument position.

`S\edge_probe.cpp`, per tier (run-time selection, confirmed by
`active_target()`):

```cpp
// reference: each row as a span of one
for (size_t r = 0; r < rows; ++r) Call(f, &a[r], &b[r], &c[r], &ref[r], 1);
// every length, every start, in list order and shuffled (seed 20261220)
for (size_t n : {1,2,...,17, 33, 1001})
  for (size_t start = 0; start < n; ++start)        // each row visits each position
    for (size_t s = start; s + n <= rows; s += n) {
      Call(f, &a[s], &b[s], &c[s], out, n);
      for (size_t i = 0; i < n; ++i) if (Bits(out[i]) != Bits(ref[s + i])) Report(...);
    }
// in place over each input in turn; all inputs and the output one buffer;
// scalar entry points against the span of one
```

| check | result | evidence |
|---|---|---|
| path identity, 27 functions × 7 tiers | 0 mismatches | `S\res\<fn>.log`, each ends `TOTAL path mismatches: 0` |
| scalar entry points (8) equal the span of one | 0 mismatches | same |
| capped build equals run-time selection, 6 tiers | 0 of 87,927 rows differ per tier | `S\res_cap_<tier>.tsv` |
| spans ending at, or starting after, an unmapped page; lengths 0–17, 33, 67; zero-length spans at unmapped and null pointers | 7,749 cases, 0 faults, 0 stray writes | `S\page_probe.log` |
| specials, domain errors, quiet-NaN payload and sign, "last NaN argument wins", `lbeta` quiet NaN, against `corvus.h` | all match on 7 tiers; domain NaNs are `0x7ff8000000000000`; no finite row gave NaN | `S\score_A.txt` |
| signalling NaN | returned unquieted (F8) | `S\score_A.txt`, `S\repro_fp.log` |
| special rows across tiers | identical on all 7 | `S\score_A.txt` |

### 3.3 Probe: finite edge rows against an oracle

`S\score_oracle.py` scores finite rows with the hunt families' own mpmath
oracles (`tools/hunt/core._score`, two forms where the family has two) at
each function's ACCURACY.md bound, 6 workers, each under
`cap_process_memory()`.

| functions | rows scored | violations | note |
|---|---|---|---|
| 18 unary | 4,735 | 0 | 8 `erfc` rows uncertified: the oracle overflows for x ≥ 1.3e154; corvus returns +0, which is correct |
| gamma_p, gamma_q, both inverses, lbeta | 3,894 | 0 | |
| beta_p, beta_q | 8,664 | 0 | worst 0.609 and 0.667 ulp |
| beta_p_inv | 4,242 of 4,332 | 0 | 30 uncertified (oracle time, overflow or memory limit). 3 rows read as violations of a 1-ULP bound on x and are not: a = b ≤ 1.3e-300 with p = 0.5 + 1 ulp lies in the regime to which `corvus.h:336-349` gives a backward-error contract, and the returned x has forward value 1 ulp from p by two forms (`S\betainv_backward.py`), which is the smallest error any double x can have there |
| beta_q_inv | 0 of 4,332 | — | the oracle did not reach it in the time available. Cover instead: bits equal `beta_p_inv(a, b, 1−q)` on all 3,125 rows where 1−q is exact, on 7 tiers (`S\qinv_identity.py`); and on a 1,960-point grid every returned x is bracketed by `beta_q` within 1 ulp (`S\rt_probe.log`; same for `beta_p_inv`) |

`exp(2^-53)` and `expm1(2^-52)` miss by 1 ulp inside the near-tie window
ACCURACY.md documents.

### 3.4 Proposed guard, shown failing

`tests/test_edge_paths.cpp` (below; `S\guard\test_edge_paths.cpp`). Public
header only. On the clean tree: `test_edge_paths: PASS (0 failures)`, 12 s,
no warning at `/W4`. On M2 it dies with `0xC0000005`; on M3 it prints
`FAIL erf lane/tail n=2 i=0 got=7ff8000000000000 want=7ff8000000001201`
and 766,931 more; on M1
`FAIL erf NaN bits n=1 i=18 got=7ff8000000000000 want=7ff8000000001201`
and 737 more (`S\guard\guard_M*.log`). It belongs in the four gating lists
so each tier runs it.

The seeded defects, applied only to the scratch copy:

```diff
 // M1, DriveUnary, n == 1
-    po[0] = op::GetLane(kernel(d, op::Set(d, pi[0])));
+    const double r = op::GetLane(kernel(d, op::Set(d, pi[0])));
+    po[0] = (r != r) ? std::numeric_limits<double>::quiet_NaN() : r;
 // M2, LoadTail
-  for (size_t k = 1; k < m; ++k) {
+  for (size_t k = 1; k <= m; ++k) {
 // M3, StoreTail
-  for (size_t k = 0; k < m; ++k) p[k] = buf[k];
+  for (size_t k = 0; k < m; ++k)
+    p[k] = (buf[k] != buf[k]) ? std::numeric_limits<double>::quiet_NaN() : buf[k];
```

```cpp
// Proposed regression guard: IEEE edges by exact bits on every path, plus
// out-of-bounds access. Run per tier under CORVUS_EXPECT_TARGET.
//  1. Reference: each edge row as a span of one.
//  2. NaN contract: any NaN argument -> the LAST NaN argument's bits, exactly
//     (payload, sign, and the documented signalling-NaN pass-through);
//     lbeta -> a quiet NaN.
//  3. Path identity, exact bits INCLUDING NaN bits: every length 1..17 and 33
//     at every rotation, and in place over each input.
//  4. Spans that end at, or start after, an unmapped page; zero-length spans
//     that point into one. A stray read or write faults.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <span>
#include <vector>

#include "corvus/corvus.h"
#include "expect_target.h"

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#else
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace {
using S = std::span<const double>;
using O = std::span<double>;
struct Fn {
  const char* name;
  int arity;
  void (*u1)(S, O) noexcept;
  void (*u2)(S, S, O) noexcept;
  void (*u3)(S, S, S, O) noexcept;
};
#define F1(n) {#n, 1, corvus::n, nullptr, nullptr}
#define F2(n) {#n, 2, nullptr, corvus::n, nullptr}
#define F3(n) {#n, 3, nullptr, nullptr, corvus::n}
const Fn kFns[] = {
    F1(erf),     F1(erfc),     F1(lgamma),      F1(erfinv),      F1(erfcinv),
    F1(digamma), F1(trigamma), F1(i0),          F1(i1),          F1(i0e),
    F1(i1e),     F1(exp),      F1(expm1),       F1(log),         F1(log1p),
    F1(log1pmx), F1(cos),      F1(sin),         F2(gamma_p),     F2(gamma_q),
    F2(gamma_p_inv), F2(gamma_q_inv), F2(lbeta), F3(beta_p),     F3(beta_q),
    F3(beta_p_inv),  F3(beta_q_inv),
};
uint64_t Bits(double d) { uint64_t u; std::memcpy(&u, &d, 8); return u; }
double FromBits(uint64_t u) { double d; std::memcpy(&d, &u, 8); return d; }
void Call(const Fn& f, const double* a, const double* b, const double* c,
          double* o, size_t n) {
  if (f.arity == 1) f.u1(S(a, n), O(o, n));
  else if (f.arity == 2) f.u2(S(a, n), S(b, n), O(o, n));
  else f.u3(S(a, n), S(b, n), S(c, n), O(o, n));
}
int g_fail = 0;
void Fail(const char* fn, const char* what, size_t n, size_t i, double got,
          double want) {
  if (++g_fail <= 20)
    std::printf("FAIL %s %s n=%zu i=%zu got=%016llx want=%016llx\n", fn, what,
                n, i, (unsigned long long)Bits(got),
                (unsigned long long)Bits(want));
}
struct Arena {  // one mapped page between two unmapped ones
  char* base;
  size_t page;
  Arena() {
#ifdef _WIN32
    page = 4096;
    base = static_cast<char*>(
        VirtualAlloc(nullptr, 3 * page, MEM_RESERVE, PAGE_NOACCESS));
    VirtualAlloc(base + page, page, MEM_COMMIT, PAGE_READWRITE);
#else
    page = static_cast<size_t>(sysconf(_SC_PAGESIZE));
    base = static_cast<char*>(mmap(nullptr, 3 * page, PROT_NONE,
                                   MAP_PRIVATE | MAP_ANON, -1, 0));
    mprotect(base + page, page, PROT_READ | PROT_WRITE);
#endif
  }
  double* End(size_t n) const {
    return reinterpret_cast<double*>(base + 2 * page) - n;
  }
  double* Begin() const { return reinterpret_cast<double*>(base + page); }
  double* Dead() const { return reinterpret_cast<double*>(base + 2 * page + 64); }
};
}  // namespace

int main() {
  if (!corvus_test::ReportAndCheckTarget()) return 2;
  const double inf = std::numeric_limits<double>::infinity();
  const double dmin = std::numeric_limits<double>::min();
  const double dmax = std::numeric_limits<double>::max();
  const double sub = std::numeric_limits<double>::denorm_min();
  const std::vector<double> vals = {
      0.0, -0.0, sub, -sub, dmin, -dmin, 0.25, 0.5, -0.5, 1.0, -1.0, 2.0, 30.0,
      -2.5, dmax, -dmax, inf, -inf,
      FromBits(0x7FF8000000001201ull),   // quiet, payload
      FromBits(0xFFF80000DEAD0002ull),   // quiet, negative, payload
      FromBits(0x7FF0000000000003ull)};  // signalling
  const size_t nv = vals.size();
  Arena ar[4];
  for (const Fn& f : kFns) {
    size_t rows = nv;  // all values, pairs or triples
    for (int k = 1; k < f.arity; ++k) rows *= nv;
    std::vector<double> a(rows), b(rows), c(rows), ref(rows), out(rows);
    for (size_t r = 0; r < rows; ++r) {
      a[r] = vals[r % nv];
      b[r] = vals[(r / nv) % nv];
      c[r] = vals[(r / nv / nv) % nv];
    }
    for (size_t r = 0; r < rows; ++r)
      Call(f, &a[r], &b[r], &c[r], &ref[r], 1);
    const bool is_lbeta = std::strcmp(f.name, "lbeta") == 0;
    for (size_t r = 0; r < rows; ++r) {  // 2. NaN contract
      const double args[3] = {a[r], b[r], c[r]};
      int last = -1;
      for (int k = 0; k < f.arity; ++k)
        if (std::isnan(args[k])) last = k;
      if (last < 0) continue;
      if (is_lbeta) {
        if (!std::isnan(ref[r]) || !(Bits(ref[r]) & 0x0008000000000000ull))
          Fail(f.name, "lbeta NaN not quiet", 1, r, ref[r], args[last]);
      } else if (Bits(ref[r]) != Bits(args[last])) {
        Fail(f.name, "NaN bits", 1, r, ref[r], args[last]);
      }
    }
    for (size_t n = 1; n <= 33; n = n < 17 ? n + 1 : 33) {  // 3. paths
      for (size_t rot = 0; rot < n; ++rot) {
        for (size_t start = 0; start + n <= rows; start += n) {
          const size_t s0 = (start + rows - rot) % rows;
          if (s0 + n > rows) continue;
          Call(f, &a[s0], &b[s0], &c[s0], out.data(), n);
          for (size_t i = 0; i < n; ++i)
            if (Bits(out[i]) != Bits(ref[s0 + i]))
              Fail(f.name, "lane/tail", n, i, out[i], ref[s0 + i]);
          if (rot == 0) {
            for (int k = 0; k < f.arity; ++k) {
              std::vector<double> t[3] = {
                  {a.begin() + s0, a.begin() + s0 + n},
                  {b.begin() + s0, b.begin() + s0 + n},
                  {c.begin() + s0, c.begin() + s0 + n}};
              Call(f, t[0].data(), t[1].data(), t[2].data(), t[k].data(), n);
              for (size_t i = 0; i < n; ++i)
                if (Bits(t[k][i]) != Bits(ref[s0 + i]))
                  Fail(f.name, "in place", n, i, t[k][i], ref[s0 + i]);
            }
          }
        }
        if (rows > 500 && rot > 2) break;  // keep the ternary sweep short
      }
      if (n == 33) break;
    }
    for (size_t n = 0; n <= 17; ++n) {  // 4. page ends and zero length
      for (int place = 0; place < 3; ++place) {
        if (place == 2 && n) continue;
        double* p[4];
        for (int k = 0; k < 4; ++k)
          p[k] = place == 0 ? ar[k].End(n)
                            : place == 1 ? ar[k].Begin() : ar[k].Dead();
        for (size_t i = 0; i < n; ++i)
          p[0][i] = a[i % rows], p[1][i] = b[i % rows], p[2][i] = c[i % rows];
        Call(f, p[0], p[1], p[2], p[3], n);  // faults on a stray access
        for (size_t i = 0; i < n; ++i)
          if (Bits(p[3][i]) != Bits(ref[i % rows]))
            Fail(f.name, "page end", n, i, p[3][i], ref[i % rows]);
      }
    }
  }
  std::printf("test_edge_paths: %s (%d failures)\n", g_fail ? "FAIL" : "PASS",
              g_fail);
  return g_fail ? 1 : 0;
}
```

Two smaller guards follow from other findings: `hunt_probe` asserting its
tier (F4), and, only if the library is changed for F5(a), `cos` and `sin`
under `FE_DOWNWARD` held to a stated distance on the two pre-SSE4.1 tiers.

---

## 3.5 Part 3: cross-target comparison with NEON (orchestrator, 2026-12-21)

Run as the brief's Part 3 says: M's `audit-neon/probe_edge.cpp` (from
`f3884b6`, by `git archive`), built on Z through the brief's wrapper
project against this tree at `61bae0b`, clang-cl Release, one build per
tier, each dump diffed line by line with `audit-neon/out/neon-edge.tsv`.
Wrapper, per-tier script, logs and dumps: `build-audit-evidence\p3\`.

| Z tier (cap) | `active target:` | shape mismatches (of 1,888,260) | lines differing from NEON (of 16,969) |
|---|---|---|---|
| native | AVX3_ZEN4 | 0 | **0** |
| AVX2 | AVX2 | 0 | **0** |
| SSE4 | SSE4 | 0 | 4 |
| SSSE3 | SSSE3 | 0 | 4 |
| SSE2 | SSE2 | 0 | 4 |

All CONFIRMED. The probe's own NaN checks (`nanprop_bad`, `nanpayload_bad`)
are 0 for every function on every tier. Classification of the 4 lines, the
same on the three non-FMA tiers:

| function | input | NEON (= AVX3_ZEN4, AVX2) | SSE4, SSSE3, SSE2 | class |
|---|---|---|---|---|
| `cos` | 2 lines, e.g. `cos(1)` | `3fe14a280fb5068b` | `…068c` | finite, 1 ulp |
| `sin` | 2 lines, e.g. `sin(2.5)` | `3fe326af0dcfcab0` | `…cab1` | finite, 1 ulp |

No NaN against a number, no infinity or zero sign, and no special input
differs anywhere. The finite differences sit on the non-FMA tiers, where
ACCURACY.md allows a different result; NEON is bit-identical to AVX3_ZEN4
as ACCURACY.md records. So NEON joins the FMA group of item 9: {NEON,
AVX3_ZEN4, AVX3_DL, AVX3, AVX2} and {SSE4, SSSE3, SSE2}, on this corpus.

Two NEON-AUDIT.md statements do not survive the dumps (CONFIRMED from
`neon-edge.tsv` itself):

- *"signaling NaN quieted"* (NEON-AUDIT.md §3.1). M's dump returns the
  input `7ff0000000000001` unchanged for `erf`, `lgamma`, `exp`, `cos` and
  the rest, as ACCURACY.md:1781-1786 documents and as Z found (F8). NEON
  does not quiet a signalling NaN either.
- *"`lbeta` also preserves the payload, though its doc says it does not"*
  (§3.1, checklist item 3). M's two- and three-argument pool holds only the
  canonical NaN `7ff8000000000000`: all 128 NaN-bearing `lbeta` tuples have
  canonical NaN arguments, so returning the canonical NaN looks like
  payload preservation. Z's `repro_fp` passes payload-carrying signalling
  NaNs and gets a fresh `7ff8000000000000` on every tier, as `corvus.h`
  documents. Drop M's checklist item 3.

## 3.6 NEON audit merged (M, `docs/NEON-AUDIT.md`, `f3884b6`)

What M established, and what it does to this report's findings. M's claims
are M's evidence; the orchestrator re-ran only §3.5.

- **Min/Max and ConvertTo differ by ISA** (M's F1, CONFIRMED on NEON,
  INFERRED for x86). Highway 1.4.0 on A64 uses FMINNM/FMAXNM (NaN-ignoring
  from either side; −0 < +0), x86 returns the second operand on NaN or equal
  zeros, and `ConvertTo(NaN)` is 0 on A64 and INT64_MIN on x86. M ran
  corvus with an x86-semantics `ops-inl.h` and with a NaN-propagating
  control: bit-identical on 16,969 edge and 2.7 M random tuples, no ASan
  report. §3.5 adds the real x86 side: Z's AVX3_ZEN4 and AVX2 are
  bit-identical to NEON on the same tuples, so the divergence reaches no
  result on this corpus. NUMERICAL-DOCTRINE.md's masked-lanes rule was
  corrected on `main` (`61bae0b`).
- **FP contraction** (M's §3.2, F2). All 19 library TUs carry
  `-ffp-contract=off` under AppleClang too; IR has no `llvm.fmuladd`, and
  each TU's FMLA/FMLS count equals its explicit `llvm.fma` count. On
  AppleClang/NEON the flag changes nothing for kernels, so a contraction A/B
  there proves nothing for GCC or MSVC. With Z's clang-cl result (19 of 19,
  and a `/fp:fast` consumer build with 0 rows different), only GCC and MSVC
  remain unchecked.
- **Two-lane tails** (M's §3.3, F3.1). On a 2-lane target the remainder is
  0 or 1, so `LoadTail`'s blend and `StoreTail`'s copy for m ≥ 2 never run.
  **This makes F3 x86-only**: the multi-element tail that M2 and M3 seeded
  defects into exists only at W = 4 and 8, and only an x86 run of the §3.4
  guard covers it.
- **No masked load or store on NEON** (M's F3.2). **F7 is x86-only**: the
  24 masked stores per AVX2 and AVX-512 target have no NEON counterpart.
- **Concurrent first dispatch** (M's §3.4). 900 TSan processes and 2,500
  plain processes (4–32 threads, dispatcher reset every round): 0 reports, 0
  mismatches, with a positive TSan control. Together with Z's 648,000-call
  probe on AVX3_ZEN4, first-call dispatch is clean on both ISAs; TSan on
  x86 and the uninstrumented `libhwy` half remain unchecked.
- **Placement on M.** Not checked by M (its §5). F1's allocator question and
  T4 still need M.

---

## 4. Checked and found clean

| brief item | check | result | status |
|---|---|---|---|
| suites | `ctest -j 6` under `CORVUS_EXPECT_TARGET`, uncapped and six capped builds | 41 of 41 on each of 7 tiers; full build 0 warnings | CONFIRMED, `S\ctest-native.log`, `S\ctest-cap-*.log` |
| 2 allocation | `llvm-nm --undefined-only corvus.lib` | imports are `memcpy`, `__chkstk`, the stack cookie, the C++ frame handler, `hwy::SupportedTargets`, `hwy::GetChosenTarget` and corvus's own tables. No allocator, no TLS, no guarded static, no lock | CONFIRMED |
| 2 scratch | source grep and objects | no `thread_local`, no static scratch in shipped sources (`src/route_census.cpp` is census builds only). Largest frames: `BetaInvVec` 10,552 bytes, `BetaInvForward` 7,416 (AVX-512) | CONFIRMED |
| 5 masked stores | `llvm-objdump -d` census | none to caller memory on any target; `LoadN`/`StoreN` unused by the driver; F7 has the internal ones | CONFIRMED, `S\masked_census.txt` |
| 6 gates | CPUID and XGETBV against `hwy::SupportedTargets()` | agree; gates cover each target's compile attributes | CONFIRMED, `S\cpuid_probe.log` |
| 6 caps | capped build against run-time selection | bit-identical, 6 tiers | CONFIRMED |
| 7 ISA flags | `compile_commands.json` of the uncapped and SSE2-capped trees | all 19 library sources share one command line; no `/arch` or `-m` flag on any file; the public header holds no inline code beyond three `constexpr int` | CONFIRMED |
| 8 contraction, clang-cl | `compile_commands.json` | `/clang:-fno-fast-math /clang:-ffp-contract=off` on all 19 library sources and on every test and bench | CONFIRMED |
| 8 contraction against consumer flags | library built with `CMAKE_CXX_FLAGS="/fp:fast /clang:-ffast-math /clang:-ffp-contract=fast"` | corvus's flags come later and win; 0 of 615,489 rows differ from the normal build on 7 tiers | CONFIRMED, `build-audit-arch-fpfast`, `S\res_arch_fpfast.tsv` |
| 8 contraction, header code a consumer compiles | `include/corvus/corvus.h` | declarations and three `constexpr int`; no floating-point code reaches a consumer's compiler | CONFIRMED |
| 8 contraction, MSVC | `build-msvc-ninja/compile_commands.json` in the main checkout, dated 2026-10-30 | `/fp:precise` on all 19 sources | CONFIRMED on that older tree |
| 8 contraction, GCC and AppleClang | `CMakeLists.txt:215-224` | same list, PRIVATE on `corvus` | INFERRED |
| 9 bit identity | §3.2, plus 200,000 seeded random in-domain inputs per function per tier | below | CONFIRMED, `S\xtier_probe.log` |
| 10 first call | 12 threads released together after `GetChosenTarget().DeInit()`, 2,000 rounds, each thread starting on a different function, lengths 1–37 | 648,000 calls, 0 mismatches, target stable | CONFIRMED, `S\conc_probe.log` (AVX3_ZEN4 only) |
| 10 state | Highway source | the chosen-target mask is one `std::atomic<int64_t>`; a first call recomputes and stores the same value, so racing first calls are idempotent | INFERRED from `hwy/targets.h`, consistent with the probe |
| 10 reentrancy | no lock, no allocation, no static scratch | a call from a pool worker cannot block or cross-wait | CONFIRMED by the import list |

**Item 9, for libstats's S4 decision.** Within corvus one value gives one
result whatever the span length, lane, tail position or aliasing, and the
scalar entry points agree. Across tiers there are two groups:

- AVX3_ZEN4, AVX3_DL, AVX3, AVX2: identical on every row tried.
- SSE4, SSSE3, SSE2: identical to each other on every row tried.

Between the groups, of 200,000 random inputs per function: `exp`, `expm1`,
`log`, `log1p`, `log1pmx`, `beta_p`, `beta_q`, `beta_p_inv`, `beta_q_inv`
0 differ; `i1` 2, `i0e` 4, `i1e` 6, `i0` 9, `lbeta` 9 (up to 2 ulp),
`lgamma` 16, `digamma` 33, `gamma_p_inv` 36, `gamma_q_inv` 43, `erfinv` 49,
`erfcinv` 59, `erf` 105, `erfc` 115, `gamma_p` 223, `gamma_q` 357,
`trigamma` 453, `sin` 915, `cos` 917; 1 ulp unless noted. On the edge rows
28 of 87,927 differ. NEON's group was not run.

The first-call probe's core:

```cpp
for (int r = 1; r <= rounds; ++r) {
  hwy::GetChosenTarget().DeInit();           // the next call anywhere is a FIRST call
  gate.store(r, std::memory_order_release);  // T spinning threads start together
  // each thread: for j in 0..26: i = (j + t + r) % 27; n = 1 + (t + j) % 37;
  //   Call(kFns[i], a[i], b[i], c[i], out, n); compare bits with the
  //   single-threaded reference; then check active_target() is unchanged
  // main waits for all threads; a 150 s watchdog exits 3 instead of hanging
}
```

---

## 5. Timing probes, in run order per machine

None was run. Each needs a quiet sitting, Release, a program that links only
the library, and `CORVUS_EXPECT_TARGET` set.

**T1 (Z first, then K, I, M): buffer placement.** `S\t1_offsets.cpp`
(compiles clean at `/W4`; not run). Usage `t1_offsets erf 4001`, then
`digamma01`, `i0` (the PERFORMANCE.md §5 bands) and `exp`.

```cpp
// For each input alignment and each in->out distance, time the same seeded
// data: median of 51 after a warm-up, as tests/bench_*.cpp do.
static double Time(Fn f, const double* in, double* out, size_t n) {
  f({in, n}, {out, n});
  double t[51];
  for (double& x : t) {
    const auto t0 = std::chrono::steady_clock::now();
    f({in, n}, {out, n});
    g_sink = out[n / 2];
    x = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / (double)n;
  }
  std::nth_element(t, t + 25, t + 51);
  return t[25];
}
// a, b: page-aligned blocks of n*8 + 3*4096 bytes; data: seeded inputs
const int in_off[] = {0, 8, 16, 32, 56};                                            // in mod 64
const int delta[] = {0, 8, 16, 24, 32, 64, 128, 256, 1024, 2048, 3392, 4032, 4088}; // (out-in) mod 4096
for (int io : in_off) {
  double* in = reinterpret_cast<double*>(a + io);
  std::memcpy(in, data.data(), n * 8);
  for (int d : delta)
    std::printf(" %7.2f", Time(f, in, reinterpret_cast<double*>(b + ((io + d) & 4095)), n));
  std::printf("\n");
}
```

Read: the first cell is printed three times for the run-to-run spread; a
row or column outside that spread is a placement effect. If the 1.50× slow
mode of §5 appears at fixed offsets, #97 has its cause and the benches need
F1's change. If the table is flat, placement of the caller's buffers is
cleared for that kernel.

**T2 (Z, K, I): thread placement.** The same bench unpinned, pinned to one
logical CPU with its SMT sibling idle, and pinned with a busy loop on the
sibling; a difference beyond the spread means recorded figures depend on
scheduling.

```bat
bench_erf.exe
cmd /c start /wait /b /affinity 0x4 bench_erf.exe
rem repeat with a busy loop started under /affinity 0x8 (the sibling of 0x4 on Z)
```
```sh
taskset -c 2 ./tests/bench_erf   # I; sibling: /sys/devices/system/cpu/cpu2/topology/thread_siblings_list
```
macOS offers no hard pinning, so on K record the unpinned spread only.

On Z, add a core-class leg: pin once to a fast-class core and once to a
slow-class core, both with the SMT sibling idle. Read each logical CPU's
class first (`GetSystemCpuSetInformation`, field `EfficiencyClass`; libstats
`tools/bench/sustained_timing.h`, `placementCpus`, does this) rather than
assuming the mask: the libstats audit found cores 0 and 4 in the fast
class. A ratio near 1.4 between the legs means every unpinned Z figure in
PERFORMANCE.md may mix the two classes.

**T3 (K first, then Z): code layout.** Two builds of one source tree that
differ only in layout:
`-DCMAKE_CXX_FLAGS=-mbranches-within-32B-boundaries` against none on K
(the Kaby Lake jump penalty), and on both machines one extra unused
function of 16, 32 and 48 bytes linked ahead of the library to shift every
kernel modulo 64. Run `bench_erf`, `bench_erfinv`, `bench_digamma`. If two
layouts of identical source differ by as much as an A/B row in §12.1 or
§13.1, those rows need both builds repeated with layouts matched, as #120
already did for constants.

**T4 (M): core class.**

```sh
./tests/bench_erf                 # default QoS
taskpolicy -b ./tests/bench_erf   # background QoS: efficiency cores only
```
and in the bench, record the core around each timed repetition and drop
those on an efficiency core:
```cpp
size_t cpu; pthread_cpu_number_np(&cpu);   // M1: 0-3 efficiency, 4-7 performance
```
The ratio of the two runs bounds what one migrated repetition does to a
median; the per-repetition record says how often it happened in the M1
passes behind §8.2 and §11.

**T5 (Z at AVX2 by run-time cap, K): masked stores (F7).** `bench_betainv`
and `bench_gammainv` on a tree where `BetaInvConsider` and `BetaInvSeedS2`
blend with `IfThenElse` in registers and store whole vectors, against the
shipped tree, two build trees. A machine with a Zen 2 or Zen 3 core would
show the microcoded `vmaskmovpd` case; the fleet has none.

---

## 6. Not checked

| what | why | what it needs |
|---|---|---|
| NEON against the mpmath oracle; Z's 87,927-row edge file on NEON; the §3.4 guard on NEON | M ran its own pool (§3.5, §3.6), not Z's rows or the oracle | on M: `edge_probe` with `--tiers=native` on `S\edges.txt`, diff against `S\res\`; §3.4 |
| `N_NEON_BF16` slice | compiled; M1 has no BF16 | an M2 or later |
| AVX2 and SSE4 as native top tiers | K and I unreachable; Z ran them capped and by run-time selection | the same on K and I |
| AVX3_SPR, AVX10_2 | compiled, but no fleet machine can run them | a Sapphire Rapids class machine, or Intel SDE (an emulator, so correctness only). Done under SDE 2026-12-23, both pass: `docs/bench-evidence/2026-12-23-sde-v1.3.0/` |
| GCC and MSVC builds (AppleClang: M, §3.6) | the brief limits Windows builds to clang-cl; other hosts unreachable | `compile_commands.json` from each preset; the edge probe on each |
| contraction A/B across compilers | same | library built with and without `-ffp-contract=off` per compiler, edge rows diffed |
| `beta_q_inv` against the oracle; 90 `beta_p_inv` rows | mpmath time and memory limits at extreme shapes | `python S\score_oracle.py <repo> S --fns=beta_q_inv --budget=3000`, repeated until `todo 0` |
| gather index range by instrumentation | not done; the page probe and the path sweep found no bad gather, but a gather that reads inside the image would not fault | record min and max index per `ops::GatherIndex` call site over the edge rows in a scratch build |
| subnormal inputs under DAZ; flags per edge row | only a benign sample was swept | extend `S\fpenv_probe.cpp` to the edge file |
| ThreadSanitizer on x86; first-call race on x86 tiers other than AVX3_ZEN4 (NEON done under TSan by M, §3.6) | not available under clang-cl here; the probe ran native only | Linux or macOS: `-fsanitize=thread` with `S\conc_probe.cpp` |
| allocator placement on macOS and Linux | K, I, M unreachable | `S\delta_probe.cpp` in 8 fresh processes on each |
| all timing | reserved by the brief | §5 |
| hunt reports' tier attribution | the hunt's build directories are not in this worktree | F4's fix, then one hunt |

---

## 7. Fix checklist, most severe first

- [ ] **F1 (bench).** Page-aligned buffers at chosen offsets; print
  `in mod 64`, `(out − in) mod 4096` and the kernel's address mod 64 with
  every figure; pin the bench thread. `tests/bench_*.cpp`,
  `tools/quiet_bench.ps1:197`, `tools/quiet_bench.sh:79`. Then run T1–T4
  and re-read PERFORMANCE.md §5, §3 (n ≥ 100,000), §12.1, §13.1, §8.2, §11.
- [ ] **F2 (library, docs).** Public run-time tier cap;
  `include/corvus/corvus.h:58`, `src/target.cpp`, USER-GUIDE.md.
- [ ] **F3 (tests).** Add `tests/test_edge_paths.cpp` (§3.4) to
  `tests/CMakeLists.txt`, the three ULP-report steps in `ci.yml` and
  `$gates` in `tools/sweep_tiers.ps1`.
- [ ] **F4 (tools).** `tests/hunt_probe.cpp` asserts its tier;
  `tools/hunt/core.py:125-135` sets `CORVUS_EXPECT_TARGET`.
- [ ] **F5 (docs; library optional).** State the FP environment in
  `corvus.h` and USER-GUIDE.md. Optional: mode-independent `ops::Round` on
  SSSE3 and SSE2, `src/ops-inl.h:221`.
- [ ] **F6 (build, docs).** Configure-time notice for `/arch:`, `-march`,
  `-m<isa>` in the flags; one line in USER-GUIDE.md.
- [ ] **F7 (library, after T5).** Register blends and whole stores in
  `BetaInvConsider`, `BetaInvSeedS2`, `GammaInvSeedS2`, `BetaR4Tiny`,
  `GammaSmallQ`, `TrigammaVec`.
- [ ] **F8 (docs).** Signalling-NaN sentence into `corvus.h`; correct the
  flag wording at `docs/ACCURACY.md:1781-1786`.
- [ ] **F9 (bench).** `-ExpectTarget` and `-t` required; value written to
  the log on both platforms.
- [ ] **F10 (build).** Warn when the system Highway is not the pinned
  version; `cmake/FindOrFetchHighway.cmake:14-18`.
- [x] **NEON F1 (docs).** NUMERICAL-DOCTRINE.md's Min/Max/ConvertTo
  sentence: done on `main`, `61bae0b`.
- [ ] **NEON F2 (docs).** One line in ENVIRONMENT.md: on AppleClang/NEON a
  contraction A/B proves nothing; the IR/object count equality of
  NEON-AUDIT.md §3.2 is the check there.
- [ ] **NEON-AUDIT.md corrections (docs).** §3.1's "signaling NaN quieted"
  is wrong, and drop checklist item 3 (`lbeta` payload); both in §3.5
  above. Fix them when that report is merged from
  `claude/audit-neon-336e11`.
- [ ] **F3 guard on two-lane targets (tests).** The guard passes trivially
  on NEON's tail; keep its x86 legs in CI (§3.6).

---

## Appendix: what was built and run

Build directories in the worktree, all Release, clang-cl 23.1.7, preset
`windows-clang-cl` with `-B`, from a vcvars64 environment:

| directory | configuration |
|---|---|
| `build-audit-clangcl` | uncapped (AVX3_ZEN4 on Z) |
| `build-audit-cap-avx3dl` | `CORVUS_DISABLED_TARGETS=HWY_AVX10_2\|HWY_AVX3_SPR\|HWY_AVX3_ZEN4` |
| `build-audit-cap-avx3` | the above `\|HWY_AVX3_DL` |
| `build-audit-cap-avx2` | the above `\|HWY_AVX3` |
| `build-audit-cap-sse4` | the above `\|HWY_AVX2` |
| `build-audit-cap-ssse3` | the above `\|HWY_SSE4` |
| `build-audit-cap-sse2` | the above `\|HWY_SSSE3` |
| `build-audit-arch-avx2` | uncapped, `CMAKE_CXX_FLAGS="/DWIN32 /D_WINDOWS /EHsc /arch:AVX2"`; targets `corvus`, `hunt_probe`, `test_span1` only (F6) |
| `build-audit-arch-fpfast` | uncapped, `CMAKE_CXX_FLAGS="/DWIN32 /D_WINDOWS /EHsc /fp:fast /clang:-ffast-math /clang:-ffp-contract=fast"`; same three targets (§4) |

Capped and flag-variant trees reuse the first tree's Highway source through
`-DFETCHCONTENT_SOURCE_DIR_HIGHWAY=<worktree>/build-audit-clangcl/_deps/highway-src`.
The cap string contains `|`, so pass it through an environment variable
inside a batch file (`S\capcfg.cmd`), not on a `cmd` command line.

Probes link `build-audit-clangcl\corvus.lib` and
`_deps\highway-build\hwy.lib` (`S\buildprobe.cmd <source> <build dir> <exe>`):

```
clang-cl /nologo /O2 /MD /EHsc /std:c++20 /I<W>\include /I<W> ^
  /I<W>\build-audit-clangcl\_deps\highway-src S\<source> /FeS\<exe> ^
  <W>\<build dir>\corvus.lib <W>\<build dir>\_deps\highway-build\hwy.lib
```

| probe | command | output |
|---|---|---|
| edge rows | `python S\gen_edges.py <W> > S\edges.txt` | 87,927 rows |
| paths and tiers | `S\edge_probe.exe S\edges.txt S\res\<fn>.tsv --fn=<fn>` | `S\res\<fn>.log` |
| capped tiers | `S\edge_probe_<tier>.exe S\edges.txt S\res_cap_<tier>.tsv --tiers=native --paths=0` | `S\res_cap_<tier>.log` |
| contract | `python S\score_edges.py S` | `S\score_A.txt` |
| oracle | `python S\score_oracle.py <W> S --fns=<list> --budget=150`, then `--report` | `S\oracle.ckpt.jsonl` |
| beta inverses | `python S\betainv_backward.py`, `python S\qinv_identity.py`, `S\rt_probe.exe` | printed; `S\rt_probe.log` |
| FP environment | `S\fpenv_probe.exe`, `S\repro_fp.exe` | `S\fpenv.log`, `S\repro_fp.log` |
| pages, zero length | `S\page_probe.exe` | `S\page_probe.log` |
| first call | `S\conc_probe.exe 2000` | `S\conc_probe.log` |
| gates | `S\cpuid_probe.exe` | `S\cpuid_probe.log` |
| tiers, run-time cap | `S\xtier_probe.exe` | `S\xtier_probe.log` |
| buffer and link placement | `S\delta_probe.exe` (8 times), `S\laybuild.cmd lay1`, `lay2` | `S\delta_probe.log`, `S\lay1.map`, `S\lay2.map` |
| masked operations | `llvm-objdump -d --no-show-raw-insn` per object into `S\dis\`, then `python S\masked_census.py S\dis` | `S\masked_census.txt` |
| seeded defects | `python S\mutate.py M1\|M2\|M3\|clean`, `S\mutbuild.cmd`, `S\mutctest.cmd`, `S\guard\buildguard.cmd <build dir> <exe>` | `S\mutctest-M*.log`, `S\guard\guard_M*.log` |

In the scratch copy `claims_check` fails in the three full-suite logs
because that copy was first made without `docs/`; with `docs/` added it
passes (re-run under M2), which is why M2 reads 41 of 41.

The scratch copy `S\mut` was left clean (`mutate.py clean`; its
`driver-inl.h` compares equal to the worktree's). No tracked file was
changed and no git command that writes was run.

---

## Orchestrator verification (2026-12-21, Z)

The orchestrator re-ran these claims itself, from the same binaries:

| Claim | Re-run | Result |
|---|---|---|
| ctest 41/41 with the tier asserted | `build-audit-clangcl` (AVX3_ZEN4), `build-audit-cap-sse2` (SSE2); and SSE2 build under `CORVUS_EXPECT_TARGET=AVX2` | 41/41, 41/41; the wrong tier fails `span1`, as it should |
| 0 path mismatches on 87,927 edge rows | `edge_probe_sse2.exe edges.txt … --tiers=native` (326 s) | 0 mismatches; output byte-identical to `res_cap_sse2.tsv` |
| Two bit-identical tier groups, 28 edge rows apart | compared `res_cap_*.tsv` pairwise | AVX3_DL = AVX3 = AVX2; SSE4 = SSSE3 = SSE2; 28 rows between groups |
| F1 placement | `delta_probe.exe` × 5 | Uncontrolled, confirmed; the table is environment-dependent (note added under F1) |
| F2 run-time cap absent; gates match CPUID | `corvus.h` read; `cpuid_probe.exe`, `xtier_probe.exe` | Confirmed |
| F3 guard | `guard\guard_clean.exe` under AVX3_ZEN4; `guard_M1.log` | PASS clean; 738 failures on M1 |
| F4 hunt probe asserts nothing | wrong-tier run of `hunt_probe.exe`; grep | exit 0; no `CORVUS_EXPECT_TARGET` in `hunt_probe.cpp` |
| F5, F8 FP environment, sNaN | `repro_fp.exe` | Log identical to the agent's: sin(1e5) 2,321,310 ULP on SSSE3/SSE2; sNaN returned with invalid raised |
| F7 masked stores | `masked_census.py dis` | Counts as reported; that every non-RIP masked load reads a constant was not re-checked |
| Contraction off, no ISA flag | `build-audit-clangcl/compile_commands.json` | 19/19 sources `-ffp-contract=off -fno-fast-math`, none with an ISA flag |
| Clean: guard page, concurrent first call | `page_probe.exe`, `conc_probe.exe 2000` | 7,749 cases, 0 faults; 648,000 calls, 0 mismatches |
| Source references | `corvus.h:58`, `ACCURACY.md:1781-1786`, `test_span1.cpp:32-48`, `hunt/core.py:43-47`, `FindOrFetchHighway.cmake:14-18`, `quiet_bench.ps1:176,197` | All say what the report says |

| Part 3, NEON comparison | run by the orchestrator, not the auditor (§3.5) | 5 tiers, 0 shape mismatches; 0/0/4/4/4 lines differ from NEON |
| F1 core classes | brief and libstats audit | The auditor's "Z homogeneous" was wrong; corrected under F1 and T2 |

Not re-run by the orchestrator: the mpmath oracle scoring (§3.3), the
mutation builds (logs read only), the `/arch:AVX2` and fast-math builds.
