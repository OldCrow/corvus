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

This file states the project's working rules and points to the maintainer notes
for each topic. The rules are the same for everyone who changes corvus. It is laid
out so that a coding agent can load it first and then only the notes a task needs.
Those notes are written for people. Maintainers use AI coding assistants here; a
maintainer directs the work, reviews it and is responsible for what is merged.

## Session Start

Fleet-wide session-start steps (architecture check, build-path selection):
[Session Start](https://github.com/OldCrow/standards/blob/main/SESSION-START.md).
The check earns its keep here: kernels dispatch per target, so a build
carried over from another machine measures the wrong tier without failing in
any visible way.

## Reading map — load on demand, not preemptively
- Kernel, generator, reference/oracle, or accuracy work →
  `docs/NUMERICAL-DOCTRINE.md`. BINDING for that work. Source comments
  and tool comments that cite "AGENTS.md" for a rule not stated here (the
  2^996 ceiling, masked-off lanes, outlining detail, generator `dps` and
  seed rules) find it in that file.
- Building, validating, benchmarking, CMake/CI edits, anything
  machine- or compiler-specific → `docs/ENVIRONMENT.md` (presets, options,
  toolchain caveats, tier capping and sweep recipes, CI design).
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
  change set as any kernel or gate change. How a defect was found and fixed
  goes in `docs/bench-evidence/ACCURACY-HISTORY.md`, not there.
- Performance numbers → `docs/PERFORMANCE.md`. MEASURED on five
  machines, but not a contract: read its "What moves a number" before
  trusting or publishing a timing. Before-and-after records go in
  `docs/bench-evidence/`, not there. Never compare ratios across different libms —
  only erf/erfc/lgamma and the elementary family are timed against a
  libm; the rest are corvus against corvus called per element.
- Measuring speed, or a hot-path change made for speed →
  [PERFORMANCE-MEASUREMENT.md](https://github.com/OldCrow/standards/blob/main/PERFORMANCE-MEASUREMENT.md)
  (the shipped artefact, the caller's shape, cold and warm). BINDING here.
- Anything user-facing — examples, API advice, explaining a bound to a
  consumer → `docs/USER-GUIDE.md`. Keep it in sync when a bound or the
  public surface changes.
- Tagging a release, or any question about what a version number
  promises → `docs/RELEASING.md` and `docs/VERSIONING.md` (accuracy
  bounds are contractual floors).
- Orienting on where a change belongs, which file holds what, or what the
  facade contains → `docs/ARCHITECTURE.md` (band diagram, layer-by-layer
  file map, boundary rules). Update `docs/architecture-layers.svg` when a
  band is added, removed, or moved; file names in it are examples, not an
  inventory.

## Architecture
Layers and the file map: `docs/ARCHITECTURE.md`. One placement rule that
source files cite here: the translation unit is the sharing/dependency
boundary, not one symbol per file — families consuming the same cores
share a TU with multiple `HWY_EXPORT`s, because splitting would
instantiate every core twice per target (docs/NUMERICAL-DOCTRINE.md,
Kernel construction).

## Build & test
Commands, presets and `CORVUS_` options: `docs/ENVIRONMENT.md`, Build
detail. Two choices there cost a whole run when missed:
- Windows — ALWAYS `cmake --preset windows-clang-cl` (Ninja + clang-cl,
  into `build-clangcl`), from a vcvars64 environment. Generic presets take
  the first compiler on PATH: mingw g++ compiles clean and mass-segfaults
  at AVX2+ (GCC PR 126741); MSVC caps at AVX2. A configure-time guard
  refuses the first and announces the second (`cmake/ToolchainGuard.cmake`).
- Release for every perf/accuracy number.
- Bump the Highway pin only with a revalidation pass: every accuracy bound
  was measured against the pinned backend.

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
  elsewhere, because a call per 2-lane vector cost NEON cos/sin 1.6×.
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
  vector calls at AVX2 and above.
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
- Public function names: the established cross-library name where one
  exists (erfinv, erfcinv); otherwise corvus's own base name + `_inv` for
  inverses (gamma_p_inv). Where both rules apply, the established name
  wins.
- Public API and examples: snake_case functions, CamelCase types. Kernel
  code, the facade and `tests/` helpers follow Highway idiom — CamelCase
  ops mirroring `hn::` names 1:1, because that mapping makes the future
  std::simd swap mechanical. Constants kCamelCase; `-inl.h` marks
  per-target headers with the toggle guard.
- Every kernel documents its approximation source, accuracy bound and
  derivation (method, exactness arguments) at the definition site; that
  prose IS the maintainer documentation, so keep it with the code. Short
  lane-variable names (`d`, `ax`, `ssq`) are the kernel idiom. Mark
  provisional work PROVISIONAL.
- Formatting and hygiene: `.clang-format` and pre-commit, enforced by the
  `precommit` CI job; layout, exclusions and table guards in PLAN.md
  (CI and tooling).
- When a rebuild is already under way to fix an error, clear corvus-owned
  warnings in the same pass and push a zero-warning build: warning noise
  hides real diagnostics (one flag-mapping bug once produced about 4,000
  and buried a genuine deprecation).
- Close an issue on a green CI run of its fix. A comment-only fix needs no
  new run, because CI would prove nothing: confirm the C++ diff is
  comment-only (strip comments and blank lines, diff against HEAD), run the
  local build, and cite the last green run on the identical code.

## Effort routing (full table: docs/NUMERICAL-DOCTRINE.md)
ESCALATE the moment a recipe task surfaces a decision — a ULP gate trips,
tiers disagree, a fit misses, or Highway behaves contrary to assumptions —
because wrong judgment there is expensive to discover. De-escalate when
high-effort work reaches pure execution of a settled plan.

## Landing changes

`main` requires verified signatures and has no required checks. Merge a PR
with `gh pr merge <n> --merge --match-head-commit <full sha>` after reading
its CI run: a squash collapses the signed history, and rebase-merge and
auto-merge are disabled. Documentation-only pushes to `main` start no CI
run (`paths-ignore`).

## Open items
See PLAN.md.
