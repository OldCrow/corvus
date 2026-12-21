# Audit brief: IEEE edge cases, placement, SIMD and threading in corvus

A prompt for the orchestrating agent of a fresh session. It carries what the
libstats audits of December 2026 found, so corvus can be checked against the
same list without re-deriving it. Written 2026-12-21 from the libstats
session; nothing here has been checked in corvus yet.

## Goal

Find every way corvus can return a wrong or path-dependent result at an
edge case, and every way its measured speed, its dispatch or its results
depend on where code and data sit, which core or tier runs them, or how the
build was configured. Include every SIMD or threading defect the existing
tests cannot see. End with a Markdown report: a severity-ordered fix
checklist with file:line references and inline repro code, verified by
building and running the suites (the fleet's audit rule). Take versions from
CHANGELOG and git tags, not from this brief.

The user needs three answers:

- Is every public function IEEE-correct on every edge case, on every target
  and at every size?
- Does corvus's library, build or bench harness need changing?
- Do any recorded claims (docs/ACCURACY.md, docs/PERFORMANCE.md,
  bench-evidence/) need re-measuring?

## Why: what surprised us in libstats

These were found by the audits, not the tests. Every one had passed CI on
four machines and five CI platforms.

- **A public function gave wrong answers on four tiers.**
  `VectorOps::vector_pow` computed `exp(y·log x)` on AVX, AVX2, AVX-512 and
  NEON, which gives:
  - NaN for any negative base (`pow(-2, 2)`);
  - NaN for `pow(0, 0)`, `pow(inf, 0)`, `pow(NaN, 0)` and `pow(1, inf)` on
    AVX-512 and NEON;
  - a finite `pow(2, 1024)`;
  - errors of up to 1319 ulp.

  SSE2 and the scalar fallback called `std::pow` and were right, so the
  answer depended on the machine and on the size (n < 8 took the fallback).
  Called in place, the AVX fixup also re-read the base it had just
  overwritten.

  The tests checked bases 0.1–2.0 with exponent 2.5, at one size, on the
  machine's own tier only. That is exactly the region where the wrong formula
  is right.
- **A result changed at a size threshold.** `logSumExpArray` with one NaN
  returned 0.0986 at n = 4 (NaN skipped) and −4606 at n = 8 (SIMD path: the
  NaN sum went through a "safe" log clamp). The library's own policy is that
  NaN propagates; neither path did.
- **Results changed with the strategy and the build.** SCALAR and
  VECTORIZED differ in the last bits on 8–46% of elements, because tails and
  small spans call libm. Gaussian `fit` changes by 47 ulp in the mean above a
  size threshold. A native and a portable build of the same source differ in
  1,704 of 4,887 output hashes, almost all of it FP contraction.
- **Nested parallel calls deadlocked.** No test made one.
- **Dispatch selected a tier on two of its four required CPU features.**
  AVX-512 was gated on F and DQ while the objects also used BW and VL.
- **The SIMD cap didn't cap corvus.** Z's "AVX2-capped" captures ran corvus
  at AVX3_ZEN4.
- **"Clock flapping" was the CPU itself.** On Z, two cores run 1.5× faster
  than the other four, and the unplaced timing thread moved between them.

The lesson for corvus: a fixed validation grid with zero violations isn't
evidence of IEEE correctness at the edges. Neither is one tier passing
evidence for the others, or one size for every size.

## Read first

- `AGENTS.md`, then:
  - `docs/NUMERICAL-DOCTRINE.md` (binding for kernel work);
  - `docs/ENVIRONMENT.md` (presets, tier capping, sweeps);
  - `docs/ACCURACY.md`, `docs/PERFORMANCE.md`, `docs/ARCHITECTURE.md`;
  - `PLAN.md`.
- In OldCrow/standards (cloned beside the repos), before orchestrating
  subagents: `AGENT-WORKFLOW.md` and `WINDOWS-TOOLCHAIN.md` §7.
- The libstats reports, on branch `dev/v3.0.0-corvus-adoption` of
  OldCrow/libstats (`C:\Users\gdwol\Development\libstats-v3.0.0` on Z):
  - `docs/PLACEMENT_SENSITIVITY_AUDIT.md` (F1–F17);
  - `docs/SIMD_THREADING_AUDIT.md` (S1–S17);
  - `tests/test_audit_regressions.cpp` (guards that failed before the fixes);
  - PLAN.md's "Placement audits" entries.

  Use them as a checklist and for their probe code. Don't assume a libstats
  finding holds in corvus until it's checked.

## Part 1, first priority: full IEEE compliance on every edge case

For **every public function** (the erf, gamma, beta and Bessel families,
their inverses, and the elementary family), check it with probes, not by
reading. Compare against a correctly rounded or mpmath reference (the
repo's generators and reference files), and against IEEE 754 and C23 Annex F
where they define the value.

**Inputs at minimum:**
- ±0, both signs where the function is odd or has a branch;
- ±smallest subnormal, the largest subnormal, ±DBL_MIN, ±DBL_MAX;
- ±inf;
- quiet NaN, and NaN with a payload;
- 1 ± ulp, −1 ± ulp;
- every region or branch boundary in the kernel and one ulp either side;
- every documented domain edge and one ulp outside it, for example:
  - `erfinv(±1)` and `erfinv` just outside ±1;
  - `gamma_p(a, 0)`;
  - `gamma_p_inv` at p = 0 and 1;
  - `lgamma` at the non-positive integers;
  - `log(-0.0)`;
  - `log1p(-1)`;
  - `expm1` overflow;
- the overflow and underflow thresholds and one ulp past them.

Exponents and parameters get the same treatment, crossed with x for the
two-argument functions (beta, incomplete gamma and beta, inverses).

**For each input, check:**
- **the value:**
  - NaN propagates;
  - the sign of zero is right;
  - infinities and limits are exact where they're defined;
  - finite results are within the function's documented ULP bound.
- **the same bits on every path:**
  - a span of one;
  - the element inside a full vector, at every lane position;
  - the element in the tail;
  - in place (output aliasing input);
  - every size 1 … 2W+1 and one long odd size (W is the lane count of each
    target).
- **the same answer on every target**, within the per-tier bounds
  ACCURACY.md states, and identical where doctrine says identical. Cover
  every compiled Highway target: run capped builds
  (`CORVUS_DISABLED_TARGETS`, `tools/sweep_tiers.ps1`) on Z, and say which
  targets need K, I or M.
- **no FP exception side effects** a caller could see, if corvus documents
  any FP environment behaviour; say if it documents none.

**Output:**
- a table per function of which of these the existing tests already cover;
- the probe results;
- every violation, as CONFIRMED with its repro;
- for each gap, a proposed regression guard that fails on a seeded defect
  (show the failure).

The `numerical-defect-hunt` skill covers this method: IEEE edge
enumeration, oracle-free identities and round trips, off-grid oracle sweeps,
and mutation of accuracy fixes. Load it for this part.

## Part 2: placement, SIMD, build and threading

Each item: what happened in libstats, then the corvus question.

1. **4K aliasing between input and output buffers** (x86, Intel and AMD).
   - *libstats:* I's 2026-11-24 finding was a corvus kernel. `erf` ran 1.5×
     slow at one output offset from its input; Zen 4 also showed it at
     offset mod 64 KiB = 64. Heap placement differs per process, so one
     capture of a bench can run slow throughout. The libstats benches now
     use one 4 KiB-aligned block with the output at page + 2048
     (`tools/bench/bench_buffers.h`, `InOut`).
   - *corvus:* `tests/bench_*.cpp` use `std::vector<double>`. Are
     PERFORMANCE.md's numbers exposed? Does any kernel make a second pass
     whose speed depends on the offset? Should a span entry point defend
     itself?
2. **Per-call allocation.**
   - *libstats:* batch kernels allocated a temporary per call. On Windows
     the cost was bimodal by process: Laplace LogPDF ran about 6× slow in
     half of all processes.
   - *corvus:* doctrine says kernels never allocate. Verify it at the span
     entry points, the dd paths, the iterative inverses, and any
     `thread_local` or static scratch.
3. **Code layout.**
   - *libstats:* on I, two copies of the same loop at different addresses
     ran 0.42 against 0.59 ns per step. K has the JCC erratum. libstats pins
     layout in `cmake/CodeLayout.cmake`.
   - *corvus:* are function and loop alignment pinned? `CORVUS_OUTLINE`
     changes what is inlined per compiler. Do the benches measure the
     placement the shipped library has? Highway is prebuilt; say what that
     leaves exposed.
4. **Bench thread placement.**
   - *libstats:* on Z (Ryzen 7 7445HS), cores 0 and 4 (Windows scheduling
     class 1) run 1.4–1.5× faster than the other four. On I, a busy SMT
     sibling slowed the throughput reference 1.45×. libstats now holds the
     timing thread on the fastest core class and each spinner on its own
     core (`tools/bench/sustained_timing.h`: `placementCpus`, `ClockPin`).
   - *corvus:* what do `tools/quiet_bench.ps1` and `.sh` do about core
     class, SMT siblings and turbo bins? Which recorded numbers mix core
     classes?
5. **Masked stores.**
   - *libstats:* fixup loops compile to a store-form `vmaskmovpd` (AVX2) or
     `vmovupd [mem]{k}` (AVX-512). On Zen+ to Zen 4 the AVX2 form is
     microcode (about 18 µops; uops.info), against 1 cycle on Intel.
   - *corvus:* what do `StoreN`, `BlendedStore`, `MaskedStore` and the tail
     handling compile to per target? Check with `llvm-objdump` on the
     Release objects.
6. **Dispatch gates and caps.**
   - *libstats:* AVX-512 was gated on F and DQ while the objects used BW
     and VL too. The libstats cap reached corvus only once libstats began
     passing `CORVUS_DISABLED_TARGETS`.
   - *corvus:* does Highway's choice match CPUID and XGETBV on each machine?
     Is `CORVUS_EXPECT_TARGET` asserted wherever a tier result is recorded?
     Which recorded per-tier numbers came from capped builds? Should
     consumers be able to cap corvus at run time?
7. **ISA flags outside dispatched code.**
   - *libstats:* `/arch:AVX512` on every file put AVX-512 instructions into
     its fallback and CPU-detection objects. Header-inline code depended on
     the consumer's ISA macros: Beta scalar at n ≥ 257 differs between a
     native and a portable build.
   - *corvus:* do any non-dispatched files or public-header code depend on
     the consumer's `/arch` or `-m` flags?
8. **FP contraction.**
   - *libstats:* contraction is on by default except in three files, and
     that accounts for nearly all of the 1,704 hashes that differ between a
     native and a portable build.
   - *corvus:* doctrine says contraction is off project-wide. Verify it per
     file in the compile commands of every preset (clang-cl, GCC,
     AppleClang, MSVC), including header code a consumer compiles.
9. **Bit identity across paths.**
   - *libstats:* see the third surprise above.
   - *corvus:* Part 1 proves vector, tail and span-of-one identity by probe.
     Record the result for libstats's open S4 decision. The user's concern is
     that under corvus adoption, which distributions agree would depend on
     which kernels each uses.
10. **Threading and global state.**
    - *libstats:* nested parallel calls deadlocked, and the pool ignored
      process affinity.
    - *corvus:* look for threads, `thread_local`, and tables built at first
      use. How does `HWY_DYNAMIC_DISPATCH` behave under concurrent first
      calls? Is corvus reentrant from a libstats pool worker?

## Part 3: cross-target comparison with NEON (added 2026-12-21)

A NEON-only audit ran on M while this one ran on Z. Its report,
`docs/NEON-AUDIT.md`, and its probes, `audit-neon/`, are on branch
`claude/audit-neon-336e11` (commit `f3884b6`), not on `main`. It found no
wrong result on NEON. Part 1's "same answer on every target" has to include
NEON, so Z produces dumps that can be compared line for line with M's.

**Use M's probe, not one of your own.** `audit-neon/probe_edge.cpp` fixes
the input pool (`basePool()`), the two- and three-argument tuples
(`subPool`) and the order of the lines. A dump from any other harness will
not line up. The probe uses only the public API and standard C++.

1. **Get the files without switching branch** (into a scratch directory;
   PowerShell's `>` writes UTF-16, so don't use `git show ... > file`):

   ```powershell
   git fetch origin claude/audit-neon-336e11
   git archive --format=zip -o $env:TEMP\neon.zip origin/claude/audit-neon-336e11 audit-neon docs/NEON-AUDIT.md
   Expand-Archive $env:TEMP\neon.zip -DestinationPath <scratch>\neon
   ```

2. **Build it once per tier**, from a vcvars64 shell with clang-cl, in new
   build directories. A wrapper project pulls corvus in with its own flags
   and Highway, so no link paths need guessing. `<scratch>\probe\CMakeLists.txt`:

   ```cmake
   cmake_minimum_required(VERSION 3.25)
   project(neon_cmp CXX)
   set(CORVUS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
   set(CORVUS_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
   add_subdirectory(${CORVUS_SRC} corvus)
   add_executable(probe_edge ${CMAKE_CURRENT_SOURCE_DIR}/../neon/audit-neon/probe_edge.cpp)
   target_link_libraries(probe_edge PRIVATE corvus::corvus)
   target_compile_options(probe_edge PRIVATE /clang:-ffp-contract=off)
   ```

   Then, per tier (the caps are `$caps` in `tools/sweep_tiers.ps1`; native
   takes no cap):

   ```powershell
   cmake -S <scratch>\probe -B <scratch>\b-<tier> -G Ninja -DCMAKE_BUILD_TYPE=Release `
     -DCMAKE_C_COMPILER=clang-cl -DCMAKE_CXX_COMPILER=clang-cl `
     -DCORVUS_SRC=<corvus checkout> "-DCORVUS_DISABLED_TARGETS=<cap>"
   cmake --build <scratch>\b-<tier>
   <scratch>\b-<tier>\probe_edge.exe --dump <scratch>\z-<tier>-edge.tsv
   ```

   Do it for native (AVX3_ZEN4), AVX2, SSE4, SSSE3 and SSE2. The probe
   prints `active target:` first: check that it names the tier you capped
   to, or discard the dump. It also exits 1 if any shape (span of one, lane
   position, tail, in place) differs from span of one on that tier; that is
   a Part 1 finding by itself.

3. **Compare each dump with `neon/audit-neon/out/neon-edge.tsv`.** The
   Windows dump has CRLF line endings (the probe opens it in text mode), so
   compare lines, not bytes:

   ```python
   import sys, collections
   a = open(sys.argv[1]).read().splitlines()   # neon-edge.tsv
   b = open(sys.argv[2]).read().splitlines()   # z-<tier>-edge.tsv
   assert len(a) == len(b) == 16969, (len(a), len(b))
   diff = collections.defaultdict(list)
   for x, y in zip(a, b):
       fx, fy = x.split(), y.split()
       assert fx[:-1] == fy[:-1], (x, y)       # same function and inputs
       if fx[-1] != fy[-1]:
           diff[fx[0]].append((fx[1:-1], fx[-1], fy[-1]))
   for f, rows in diff.items():
       print(f, len(rows), rows[:3])
   ```

   Each line is `function arg... result`, all as 64-bit hex.

4. **Classify every differing line.**
   - A finding whatever ACCURACY.md says: NaN on one target and a number on
     the other; a different infinity or zero sign; a different result for a
     NaN, ±inf or ±0 input.
   - A NaN on both sides with a different payload or sign: record it and
     check it against the NaN contract in `include/corvus/corvus.h`.
   - A finite difference: expected only where ACCURACY.md gives that
     function different bounds or results per tier (the tiers without FMA,
     SSE2 to SSE4, are the usual case). Elsewhere ACCURACY.md records NEON
     as identical to native AVX3_ZEN4, so any difference there is a finding.

5. **Report** the per-tier differences in the Part 1 section of the
   deliverable, and merge NEON-AUDIT.md's findings into it. NEON-AUDIT.md
   also corrects a claim this brief relied on: on A64, Highway's Min/Max
   are FMINNM/FMAXNM, which ignore NaN (NUMERICAL-DOCTRINE.md now says so).

## Constraints

- Read-only except the report and scratch files: no edits to tracked files.
  Subagents do not commit, push or switch branches; the orchestrator does,
  and only when the user asks.
- Windows: build only with `cmake --preset windows-clang-cl` from a vcvars64
  environment (mingw g++ miscompiles at AVX2+; MSVC is capped at AVX2).
  Use new build directories; don't rebuild the user's existing trees.
- Correctness probes run any time. Timing needs the user's go-ahead for a
  quiet sitting, and comes from Release builds only. Propose timing probes
  instead, cheapest and most decisive first, with inline code and the
  machine each needs:
  - Z: Zen 4, AVX-512, Windows, two core classes;
  - K: Kaby Lake, AVX2, macOS, JCC erratum, no hard affinity;
  - I: Ivy Bridge, AVX without FMA, Linux;
  - M: Apple silicon, NEON.
- Mark every claim CONFIRMED (code, object or test evidence) or INFERRED.
  Before reporting, the orchestrator checks the subagents' key claims itself.
- Never compare speed ratios across different libms (AGENTS.md).

## Suggested shape

An orchestrator plus four subagents with narrow briefs, in parallel, each
writing results as it goes:

- **A. IEEE edge cases** (Part 1), the largest. Split it by function family
  if one agent can't hold it.
- **B. Bench harness and placement** (items 1, 3, 4).
- **C. Kernels, dispatch and build** (items 2, 5, 6, 7, 8).
- **D. Threading and test coverage** (item 10, and Part 1's coverage table).

The orchestrator merges the results into one report and verifies them.

## Deliverable

`docs/PLACEMENT-SIMD-THREADING-AUDIT.md` (new; uncommitted until the user
says), shaped like the libstats reports:

1. Summary: the answers to the goal's three questions.
2. Findings, most severe first: wrong results, then anything that biases
   recorded numbers, then speed. For each:
   - file:line;
   - mechanism;
   - the tiers and OSes it affects;
   - CONFIRMED or INFERRED;
   - change type (library, build, bench, docs);
   - what it invalidates in ACCURACY.md or PERFORMANCE.md;
   - a probe with inline code.
3. The Part 1 coverage table, and the proposed regression guards.
4. What was checked and found clean.
5. Timing probes in run order, per machine.
6. What was not checked.
7. The fix checklist.
