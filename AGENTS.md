# corvus — Agent Guide

C++20 library of SIMD-vectorized statistical special functions (erf/erfc
and inverses, lgamma, lbeta, digamma/trigamma, incomplete gamma/beta and
their inverses, Bessel I0/I1 with scaled variants, and the elementary
family exp/expm1/log/log1p/log1pmx/cos/sin — full-double-range,
accuracy-first) with runtime multi-target dispatch via Google Highway.
Design goals: audited accuracy (documented ULP bounds per kernel per
target), clean-room provenance (MIT), swappable SIMD backend. Fills the
gap between SLEEF/Highway-contrib transcendentals and SciPy-level
special-function coverage.

## Session Start

Fleet-wide session-start steps (architecture check, build-path selection):
[Session Start](https://github.com/OldCrow/standards/blob/main/SESSION-START.md).
The check earns its keep here: kernels dispatch per target, so a build
carried over from another machine measures the wrong tier without failing in
any visible way.

## Reading map — load on demand, not preemptively
- Kernel, generator, reference/oracle, or accuracy work →
  `docs/NUMERICAL-DOCTRINE.md` (hazard rules, test doctrine, generator
  recipes, oracle doctrine, effort routing). BINDING for that work.
- Building, validating, benchmarking, CMake/CI edits, anything
  machine- or compiler-specific → `docs/ENVIRONMENT.md` (fleet table,
  toolchain caveats, tier capping/sweep recipes, CMake standard, CI
  design).
- CMake and CI edits also follow the fleet standards repo
  (https://github.com/OldCrow/standards — CMAKE-HOUSE-STYLE.md,
  CI-HOUSE-STYLE.md); ENVIRONMENT.md links the relevant sections.
- Windows signing or SSH failures, Defender quarantine, locked-screen
  timing runs → [WINDOWS-TOOLCHAIN.md](https://github.com/OldCrow/standards/blob/main/WINDOWS-TOOLCHAIN.md).
- Taking a kernel from libstats or libhmm into corvus →
  [NUMERICAL-KERNEL-PROMOTION.md](https://github.com/OldCrow/standards/blob/main/NUMERICAL-KERNEL-PROMOTION.md).
- What each repo document is for, and how they cross-reference →
  [DOC-CONVENTIONS.md](https://github.com/OldCrow/standards/blob/main/DOC-CONVENTIONS.md).
- Session state, decisions, open items, shipped-family records →
  `PLAN.md` (full design texts live in its git history).
- Audited accuracy claims → `docs/ACCURACY.md`; update it in the same
  change set as any kernel or gate change.
- Performance numbers → `docs/PERFORMANCE.md`. MEASURED on four
  machines (its own status line), but not the same standing as
  ACCURACY.md: some bands (§5) read in two speed modes. Never quote it as
  an accuracy claim, and never compare ratios across different libms —
  only erf/erfc/lgamma and the elementary family are timed against a
  libm; the rest are corvus against corvus called per element.
- Anything user-facing — examples, API advice, explaining a bound to a
  consumer → `docs/USER-GUIDE.md` (what corvus does/does not provide,
  the returned-vs-composed accuracy rule, pair-selection rules of thumb).
  Keep it in sync when a bound or the public surface changes.
- Tagging a release, or any question about what a version number
  promises → `docs/RELEASING.md` (the checklist, tag↔version script,
  binary-channel prerequisites) and `docs/VERSIONING.md` (API and
  accuracy-bound stability policy — bounds are contractual floors).
- Orienting on where a change belongs, or on what the facade contains →
  `docs/ARCHITECTURE.md` (band diagram + layer-by-layer notes). VISUAL
  REFERENCE ONLY: it restates the Architecture section below in picture
  form and adds no constraint the non-negotiables do not already carry.
  Update `docs/architecture-layers.svg` when a band is added, removed, or
  moved; file names in it are examples, not an inventory.

## Architecture
- `include/corvus/corvus.h` — public API: `std::span` in/out, plus
  scalar entry points for the incomplete gamma/beta family; std-only,
  Doxygen. Highway never appears in public headers.
- `src/ops-inl.h` — the ~40-op SIMD facade; the ONLY file allowed to touch
  `hn::`. All kernels are written against `ops::` (aliased `op::` inside
  every kernel header), which is what keeps the backend swappable
  (std::simd later = reimplement this file, nothing else — since #8 even
  `active_target()` reaches the backend through `ops::TargetName()`).
- `src/<fn>.cpp` — one TU per function family; the TU boundary is the
  sharing/dependency boundary (families consuming the same cores share a
  TU with multiple HWY_EXPORTs). Per-target pattern: `HWY_TARGET_INCLUDE`
  + `foreach_target.h`, kernel in `corvus::HWY_NAMESPACE`, `HWY_ONCE`
  section with `HWY_EXPORT` + public dispatch wrapper. The loop itself
  lives in `src/driver-inl.h` (`DriveUnary/Binary/Ternary` — one
  full-vector+tail shape, a one-element fast path and the debug
  span-length assert); each Impl
  is a one-line forwarder into it; `DriveScalarBinary/Ternary` serve the
  scalar entry points.
- `src/dd-inl.h` / `src/dd_special-inl.h` / `src/<fn>_dd-inl.h` —
  double-double primitives, shared dd specials (Log1pmxDd/Expm1Dd), and
  corvus-owned transcendental cores (exp_dd/log_dd, mantissa+exponent
  form so scaling rounds last).
- `tests/` — ctest gates against checked-in reference sets, registered in
  dependency order. Smoke tests use lengths that are non-multiples of
  lane counts so the tail path is exercised; every ULP gate
  evaluates its reference set as two calls (lengths N-3 and 3) so the
  tail also runs on lane-multiple sets.

## Build & test
Linux/macOS:
```sh
cmake --preset release -G Ninja   # generic presets pin no generator; pass -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```
Windows — ALWAYS the clang-cl preset, from a vcvars64 environment.
Generic presets take the first compiler on PATH: mingw g++ compiles
clean and mass-segfaults at AVX2+ (GCC PR 126741); MSVC caps at AVX2.
A configure-time guard refuses the first and announces the second
(`cmake/ToolchainGuard.cmake`; details in `docs/ENVIRONMENT.md`).
```sh
cmake --preset windows-clang-cl   # pins Ninja + clang-cl; builds into build-clangcl
cmake --build build-clangcl
ctest --test-dir build-clangcl --output-on-failure
```
Release for every perf/accuracy number. Options are `CORVUS_`-prefixed
(`CORVUS_DISABLED_TARGETS` tier capping, `CORVUS_SANITIZE`,
`CORVUS_DEV_WARNINGS`, `CORVUS_BUILD_TESTS`/`CORVUS_BUILD_EXAMPLES`, …). Highway via `find_package` or pinned
FetchContent — bump the pin only with a revalidation pass. Presets,
capping recipes, sweep scripts: `docs/ENVIRONMENT.md`.

## Non-negotiables (traps that bite silently; detail in the reference docs)
- Never touch `hn::` outside `src/ops-inl.h`. Kernels never allocate.
  Vector, tail and a span of one run the SAME kernel on live lanes — no
  scalar libm fallback.
- Call `HWY_DYNAMIC_DISPATCH` from inside `namespace corvus` — a
  single-target cap build breaks otherwise, and only the SSE2 sweep
  catches it.
- Outline region cores AND per-lane drivers from day one; MSVC codegen
  time is superlinear in function size. Hot per-vector regions use
  `CORVUS_OUTLINE` (src/ops-inl.h): `HWY_NOINLINE` under MSVC, inlined
  elsewhere, because a call per 2-lane vector cost NEON cos/sin 1.6× (#43).
  Rare-path regions behind an `AllFalse`/`AllTrue` skip stay `HWY_NOINLINE`
  everywhere, and so do their constants: a special-value select runs only
  behind a branch, and a dispatched `Impl` takes pointers and a length, not
  `std::span` by value (both in docs/NUMERICAL-DOCTRINE.md, Kernel
  construction). Reassess the whole split if MSVC ever becomes properly
  supportable under Highway (AVX-512 dispatch included) — PLAN.md.
- A new function family goes, in dependency position, into all FOUR
  gating lists: tests/CMakeLists.txt, the three ULP-report steps in ci.yml,
  and the `$gates` array in tools/sweep_tiers.ps1. ctest auto-discovers;
  the other three silently omit. A fifth, non-gating list — the default
  `-Targets` array in tools/quiet_bench.ps1 and the TARGETS default in
  tools/quiet_bench.sh — list every family bench (component benches
  excepted, see docs/PERFORMANCE.md) and need the family's `bench_*` too.
  `bench_span1` and `bench_cold` measure caller shapes, not a family,
  and stay out of both.
- Assert the tier, never assume it: validate under
  `CORVUS_EXPECT_TARGET=<tier>` and confirm the active target before
  trusting any tier result. Windows validation numbers come from clang-cl
  ONLY — MSVC is capped at AVX2, and mingw GCC miscompiles by-value
  vector calls at AVX2 and above (GCC PR 126741; safe only for the
  128-bit tiers).
- Accuracy claims are made per SIMD tier only after native-silicon
  validation.
- Clean-room only — no ports of GPL/LGPL code. FP contraction is OFF
  project-wide; fusion is requested in source (`ops::MulAdd`), never
  inferred.
- Generated tables and reference files are checked in; regenerate only
  when method or point selection changes, re-run ULP gates after.
  Generators self-check and exit non-zero on a missed budget — trust the
  printed budget over any comment.

## Conventions
- Public/non-SIMD code: snake_case functions, CamelCase types (house
  style). Public function names: use the
  established cross-library name where one exists (erfinv, erfcinv);
  otherwise corvus's own base name + `_inv` for inverses (gamma_p_inv).
  Where both rules apply, the established name wins. Kernel code and the facade follow Highway idiom — CamelCase
  ops mirroring `hn::` names 1:1 (that mapping is what makes the future
  std::simd swap mechanical). Constants kCamelCase. `.h`/`.cpp`;
  `-inl.h` for per-target headers with the toggle guard.
- `include/corvus/` is the installed public surface; everything under
  `src/` is implementation.
- Public headers carry Doxygen. Kernel internals carry prose derivation
  blocks (method, error bounds, exactness arguments) at the definition
  site — that math commentary IS the maintainer documentation, and short
  lane-variable names (`d`, `ax`, `ssq`) are the numerical-kernel idiom.
- Every kernel documents its approximation source and accuracy bound at
  the definition site; provisional work is marked PROVISIONAL.
- Layout: 2-space indent in `src/` and `tests/` (Highway idiom), 4-space in
  `examples/` (consumer style), 80 columns; `.clang-format` (Google base,
  `examples/.clang-format` overrides the indent) is enforced by pre-commit.
  Test-harness helpers in `tests/` use CamelCase (Highway idiom,
  grandfathered) — the snake_case rule above applies to the public API and
  examples.
- Pre-commit (`.pre-commit-config.yaml`): whitespace, EOF, LF line endings,
  YAML/JSON checks, and clang-format. `python -m pre_commit install` enables
  it locally; the `precommit` CI job runs the same config on all files.
  Generated data (`src/*_data.*`), `tests/data/` and `docs/bench-evidence/`
  are excluded and keep their bytes. clang-format reflows a braced table
  into one element per line; wrap a table you want kept in
  `// clang-format off` / `on`.

## Effort routing (full table: docs/NUMERICAL-DOCTRINE.md)
Design, error budgets, and oracle construction are frontier work;
settled-design implementation is mid-tier; documented recipes and
bookkeeping are small-model work. ESCALATE the moment a recipe task
surfaces a decision — a ULP gate trips, tiers disagree, a fit misses, or
Highway behaves contrary to assumptions. De-escalate when high-effort
work reaches pure execution of a settled plan.

## Landing changes

`main` requires verified signatures and has no required checks. Merge a PR
with `gh pr merge <n> --merge --match-head-commit <full sha>` after reading
its CI run: a rebase-merge re-creates the commits unsigned and is refused, a
squash collapses the signed history, and GitHub auto-merge would merge at
once. Documentation-only pushes to `main` start no CI run (`paths-ignore`).

## Open items
See PLAN.md.
