# corvus — Numerical Doctrine

Loaded on demand via AGENTS.md's reading map. BINDING for kernel,
generator, reference/oracle, and accuracy work. For machines, builds,
tier capping, and CI see `docs/ENVIRONMENT.md`.

## Kernel construction

- **TU boundary = sharing/dependency boundary**, not one-symbol-per-file:
  functions that consume the same kernel cores stay in one TU with
  multiple HWY_EXPORTs (erfinv + erfcinv both route onto both shared
  cores — splitting would instantiate every core twice per target for
  nothing); split within a family only when dependency sets differ
  materially (erf.cpp stays free of erfc's dd/exp_dd/tail-data
  dependencies, and a consumer linking only erf pulls only erf.o).
- Per-target pattern: `HWY_TARGET_INCLUDE` + `foreach_target.h`, kernel in
  `corvus::HWY_NAMESPACE` written against `ops::`, then `HWY_ONCE` section
  with `HWY_EXPORT` + public dispatch wrapper. Call `HWY_DYNAMIC_DISPATCH`
  from *inside* `namespace corvus` — with a single compiled target (the
  SSE2 cap) Highway collapses it to `N_SSE2::FUNC`, and a globally
  qualified call then names a namespace that does not exist. It compiles
  at every other tier, so the cap sweep is what catches it.
- **Outline heavy kernels from day one**: region cores AND the per-lane
  driver of any non-trivial family are `HWY_NOINLINE` (gamma and erfinv
  are the pattern). MSVC's optimizer is superlinear in function size —
  fully inlined, each export becomes one enormous function per target
  (the driver inlines at each call site of an export: one value, full
  vector, tail) and cl.exe codegen for one such TU reached ~15–17 minutes,
  killing the CI Windows job at its 25-minute timeout twice (2026-07-29)
  before outlining brought the whole library to ~4 minutes. Bit-identity
  is guaranteed by contraction-off (verify anyway: ULP tables
  byte-compare across the boundary change). Keep genuinely small hot
  helpers inline — outlining erfinv's central polynomial cost a measured
  0.5–0.7 ns/el on its 3 ns/el fast path for no meaningful codegen
  relief, and was reverted. MEASURED EXEMPTIONS (recorded 2026-08-29;
  the rule is a build-time tool, not an end in itself): lgamma's cores
  and LgammaVec stay HWY_INLINE — the 2026-08-11 retro pass measured that
  outlining its log call alone (today the shared OutlinedLogDd,
  log_dd-inl.h) met the build-time goal (193 s → 72 s) and
  stopped there deliberately; erf/erfc carry no HWY_NOINLINE at all —
  they are the cheapest TUs in the library and have never shown a
  build-time problem; the elementary family's Vec wrappers (ExpVec,
  LogVec, Log1pVec, CosVec, SinVec; TrigVec under Cos/Sin) stay HWY_INLINE
  too, because each is a thin composition (fast path, AllTrue check, dd
  fallback) and the heavy regions it calls (ExpFast, LogFast, ExpDdVec,
  LogDdVec, OutlinedLogDd, TrigReduce, TrigCores, TrigReducePh) are the
  outlined ones. Each exemption is void the moment its TU shows up
  in a slow-build report. The per-family DRIVER loop lives in
  src/driver-inl.h (DriveUnary/Binary/Ternary): each family's exported
  Impl is a dispatch-table root that is never inlined, so every
  instantiation is one outlined driver per family per target and the
  MSVC rule applies per instantiation, unchanged. MSVC additionally gets
  `/d2ReducedOptimizeHugeFunctions` on the four heaviest TUs (gamma.cpp,
  beta.cpp, gammainv.cpp, betainv.cpp; CMakeLists; real MSVC only,
  clang-cl rejects /d2 flags) —
  erfinv needed no such flag once outlined. Hot per-vector regions use
  `CORVUS_OUTLINE` (src/ops-inl.h, #43): `HWY_NOINLINE` under MSVC,
  inlined elsewhere, because a call per 2-lane vector cost NEON cos/sin
  1.6×. Rare-path regions behind an `AllFalse`/`AllTrue` skip stay
  `HWY_NOINLINE` on every compiler.
- dd layer: `src/dd-inl.h` holds the double-double primitives (Fast2Sum,
  TwoSum, TwoProd, DdAdd/DdMul/DdRecip, DdSqrt, DdRecipDd), written
  against `ops::` like everything else. Exact residuals go through
  `ops::ProdLow`, never a bare `MulSub` — same FMA-capability hazard as
  `ops::SquareLow`. `src/dd_special-inl.h` holds shared dd specials one
  layer up (Log1pmxDd, Expm1Dd), consumed by gamma, beta, their inverses,
  and the public expm1/log1pmx, gated by
  `test_dd_special`. `src/<fn>_dd-inl.h` are corvus-owned transcendental
  cores (exp_dd, log_dd), internal only: they return mantissa + exponent
  so a consumer folds its own factors in before the power-of-two scaling
  rounds anything — that is what keeps a subnormal result at one rounding.
- **Highway `contrib/math` is below contract and is never exported**
  (2026-08-21 fleet review): its documented bounds
  (Log 4 ULP; Sin/Cos 3 ULP and only for |x| ≤ 39000; no Pow) sit under
  corvus's accuracy-first contract, so no public corvus function may be
  backed by it. Internal use through the facade is permitted where the
  consuming kernel's audited budget absorbs a ~1-ULP transcendental —
  `op::Exp` in gammainv/betainv's Newton/Picard steps is the existing,
  gated example. That usage is part of those kernels' measured bounds,
  never a public claim.

- **A dispatched function takes pointers and scalars, never a small
  aggregate by value** (v1.2.1). Under the Windows x64 convention an
  aggregate over 8 bytes travels as a pointer to a copy, and the copy of
  a `std::span` is one 16-byte load of what the caller wrote as two
  8-byte stores. That load cannot be forwarded, waits for both stores to
  retire, and so makes each call wait for the one before it: a loop of
  one-value calls ran at the kernel's latency, about twice its
  throughput. The public wrappers keep `std::span`; every `Impl` takes
  `(const double*..., double*, size_t)`. The same failure has a second
  home in any wide or masked load from memory the caller has just
  written, which is why the driver assembles a short tail in registers
  and a span of one element skips the tail altogether
  (src/driver-inl.h). `tests/test_span1.cpp` holds the results equal.
  The fleet form is rule 7 of OldCrow/standards
  PERFORMANCE-MEASUREMENT.md; this entry is corvus's instance of it.
- **Every public wrapper starts with `detail::FpEnvGuard guard;`**
  (src/fp_env.h, #137), and a scalar entry point also passes each argument
  and its result through `detail::Fence`. Without them a caller running with
  flush-to-zero on gets wrong results. A new public function needs both
  forms, and a row in each table that lists the functions by name:
  `tests/test_fp_env.cpp` and `tests/test_edge_paths.cpp`. Neither finds a
  function it is not told about.
- **Aggregate-initialize a struct with vector members at every
  construction site; never default-construct it. Write a per-target
  helper as a free function, not a lambda.** An implicitly generated
  default constructor, like a closure type's `operator()`, is
  instantiated outside the per-target attribute region, and the
  NEON_BF16 slice then refuses to inline `Vec128`'s `always_inline`
  constructors into it. It fails at build, but only on a BF16-capable
  Apple core, so it passed locally and broke macOS CI twice
  (src/betainv-inl.h: `BetaInvCtx`, `BetaInvFwdOut`). Source comments cite
  this rule as "AGENTS.md".
- **A rare-path constant stays behind a branch** (v1.2.1; rule 8 of the
  same standard). An
  unconditional select of a special value (`IfThenElse(mask, Set(d, c),
  res)`) compiles, on the AVX-512 targets, to a merge-masked load of the
  constant from memory. With an all-false mask it reads nothing, so it
  never maps its page; and while that page is unmapped each execution
  takes a slow path (about 90 ns a vector on Zen 4 under Windows,
  measured on `erfcinv`: 4x its whole central kernel). Whether it bites
  depends on where the linker put the constant, so two programs running
  the same machine code differ. Test once whether any lane can be
  special and skip the block; inside it, run each select only when its
  mask has a lane. This is the outlining rule for rare-path regions,
  applied to their constants. `tests/test_masked_const.cpp` is the
  guard. The mechanism is inferred from on/off experiments, not from
  hardware counters; other kernels still carry the shape (#97).

## Numerical hazard rules

- Vector and tail paths must be the same code path (the same kernel
  invocation on a padded vector, or on one broadcast value;
  src/driver-inl.h), never a scalar libm fallback for the tail.
- Any op whose CORRECTNESS depends on FMA fusion (exact residuals like
  fma(a,b,-fl(a*b))) must be capability-guarded in the facade — Highway
  emulates MulAdd/MulSub as mul-then-add on non-FMA targets (SSE2/SSSE3/
  SSE4), which silently zeroes exact residuals. See ops::SquareLow.
- Masked-off lanes still EXECUTE every op, including gathers. Any gather
  whose index derives from lane VALUES (e.g. erf's round(ac*256); unlike
  log_dd's bit-masked slot index, which is bounded by construction) must
  have its input NaN/domain-scrubbed first — a discarded lane's NaN
  otherwise reaches the index or not by platform accident, and Highway's
  debug bounds assert can trip. Highway 1.4.0's Min/Max and ConvertTo
  disagree across ISAs on NaN: x86 minpd/maxpd return the second operand,
  so Min(NaN, c) = c but Min(c, NaN) = NaN; A64 uses fminnm/fmaxnm,
  which return the number from either side; ConvertTo(NaN) is INT64_MIN
  on x86 (cvttsd2si) and 0 on A64 (fcvtzs). erfc.cpp's nan mask and erfinv's
  HalleyMid scrub are the pattern.
- The non-FMA fallback in ops::SquareLow/ProdLow is Dekker's split, and its
  intermediate a*(2^27+1) OVERFLOWS for |a| > 2^996 (~6.7e299). A kernel
  whose operands can reach that range must scale by a power of two first
  and scale back after — exact, and linear in the operand, so it stays one
  code path for every target rather than a non-FMA special case. lgamma's
  Stirling product is the first kernel to need it; it read as correct on
  every FMA target and only the capped SSE sweep exposed it.
- The same residual has a FLOOR: once |a*b| falls below ~2^-968 it is not
  representable on the 2^-1074 grid, so Dekker's partial products round
  on non-FMA tiers (gross) and even a fused MulSub rounds it (mild). A
  dd primitive fed tiny operands prescales UP by an exact power of two:
  LogDdAny (2^600), DdDivDd (#59: 2^600 below a 2^-900 divisor). DdSqrt
  has the floor documented, not prescaled [DECIDED 2026-10-18, user]: no
  caller reaches it, so a new caller that can is the one that adds the
  prescale.
- **Every Dekker-product site states its floor argument** [2026-10-22,
  user; #82 T4]. The two bullets above say what a caller must do, but
  nothing checked that callers did. M-5/#73 is the incident: erfinv fed
  subnormal y through DdMulD with no prescale, 2 ULP on SSE4/SSE2. Every
  call of TwoProd, DdMul, DdMulD or ProdLow/SquareLow outside
  dd-inl.h/ops-inl.h carries
  `// FLOOR: <operand range, and the predicate, clamp or prescale that
  guarantees it>`, on the call or once at the head of its function.
  "Operands are O(1)" counts only when it names the predicate that bounds
  them. An argument that turns out false is a finding: fix it in the same
  change or file it. Every site carries an argument; CI's Linux job runs
  `tools/hunt/floor_lint.py --strict`.
- FP contraction is OFF project-wide (`CORVUS_FP_FLAGS`): the dd exactness
  proofs assume IEEE ops as written; fusion is requested in source
  (`ops::MulAdd`), never inferred by the compiler.
- **Copied code has twins; a fix reaches every twin** [2026-10-21, user].
  Several kernels carry deliberate copies of another's logic, and a copy
  passes its own gates while it drifts: each family's gates measure only
  that family's bound. Two rules:
  1. Every copied site carries `// TWIN: <file> <function or block>`
     naming its source, and the source names each copy back the same way.
     A call into shared code (gammainv's forward calling GammaTemme) is not
     a twin; a re-implementation of the same steps is.
  2. A fix commit greps the changed pattern and the TWIN markers, then
     either fixes each twin in the same change or files an issue naming it.
     The commit message lists the twins and what happened to each.
  3. Claims have twins too [#77]. When docs/ACCURACY.md states the same
     mechanism or bound for two families (gammainv's and betainv's
     deep-small and subnormal errata), each statement carries
     `<!-- TWIN: "<section>", <paragraph> -->` naming the other. A
     correction to one claim reaches the other in the same change.
  Incidents: #47's R4 seam fix (beta-inl.h, order row 5) missed
  BetaInvForward's copy of the router until #55 traced a betainv failure
  to it (row 9). #57's z.lo fold and #64's dd G (gamma's Temme tail) missed
  beta's copy of that tail, whose 3-ULP R3 bound absorbed it (row 12b);
  #69 (row 12c) brought beta's tail level, and the shared GammaTailG now
  serves gamma, beta and erfc (#74). #84's router predicate reached all
  its twins in one change (row 12k).

## Test doctrine

- ctest executables compare against libm/reference values. Smoke-test
  lengths are deliberately non-multiples of lane counts to exercise the
  tail path; every ULP gate additionally evaluates its reference
  set as two calls of lengths N-3 and 3, so the tail runs on every
  tier even for the five sets whose row counts are lane multiples.
- **Tests are registered in DEPENDENCY order, not development order** (dd
  cores first, then every family after the cores it consumes), so a
  shared-core regression fails under its own name rather than a
  consumer's. Within that constraint a new family is appended at the end
  (bessel and lbeta sit after betainv for that reason, not because they
  depend on it).
- **A new function family must be added in its dependency position to all
  FOUR explicit lists**: tests/CMakeLists.txt, the three `ULP report`
  steps in .github/workflows/ci.yml, and the `$gates` array in
  tools/sweep_tiers.ps1 — ctest picks new tests up automatically, but the
  report steps and the Ryzen sweep enumerate binaries explicitly and
  silently omit anything not added (the gamma pair shipped one commit
  without its CI reports before this rule existed). The default `-Targets`
  array in tools/quiet_bench.ps1 and the `TARGETS` default in
  tools/quiet_bench.sh are a fifth, non-gating enumeration of the same
  kind for the benches: they list every family bench (component benches
  excepted, see docs/PERFORMANCE.md), so a new family's `bench_*` goes in
  both. `bench_span1` and `bench_cold` measure caller shapes, not a
  family, and stay out.
- A test for an *internal* kernel compiles the kernel header itself
  through foreach_target and so uses `corvus_kernel_test_target()`, which
  links `hwy::hwy`, adds the source root, and — the part that matters —
  applies `CORVUS_HWY_TARGET_DEFS` so the test sees the same target set as
  the library. Such a test also asserts its own dispatched target equals
  `corvus::active_target()`.
- `tests/test_guards.cpp` (#53) checks what the reference sets cannot
  reach: scalar = span, sign/range, beta reflection symmetry and the
  inverse bracket over seeded grids. An open defect the grids reach is a
  STRICT known-defect band tagged with its issue: the test fails on any
  failure outside the bands and on a band that stops failing, so a fix
  deletes its own band in the same commit. Never widen a band to absorb
  a new failure; file an issue.
- **Every public ULP gate also gates real error** (#82 T1; method in
  ACCURACY.md, Methodology). Regenerating a reference file means
  re-annotating it (`python tools/hunt/annotate.py <key>`, which fails on
  any row that is not correctly rounded) and re-measuring its pins
  (`python tools/hunt/pins.py --write`, then review the diff). Never raise
  a pin to absorb a regression: a pin above the contract ceiling names its
  issue, and only the fix row lowers it.
- **Every public reference file carries the hunt strata** (#82 T3): seam
  bit-neighbourhoods and full-mantissa bands, subnormal inputs and
  outputs, dense fills, near-tie rows (within 1/32 ulp of a midpoint) and
  extreme cross-products, drawn by `tools/hunt/strata_append.py` from the
  same strata definitions the hunt runs (point helpers in
  `refgen_common`). A new seam or stratum goes into its hunt family and
  reaches the gates through a `--replace` run. `tests/data/ref_counts.txt`
  fixes every file's row count per stratum; LoadRef fails on any
  difference, so a generator change that adds or drops rows updates the
  counts in the same commit (`strata_append.py --count FILE`). A row that
  breaks a published bound sits in a `deferred:#NN` section that names
  its issue: counted, not gated, until the fix row deletes the section
  header and shows the gate failing first with `CORVUS_REF_DEFERRED=1`.
- **Every bound has one statement** (#82 T6). `tests/data/bounds.txt`
  carries each gated region's enforced bound and its published contract.
  The gates fail on any bound the table does not hold (CheckBound in
  tests/ulp_utils.h). The `claims_check` ctest (`tools/claims_check.py`)
  fails when a marked claim in README, USER-GUIDE, corvus.h or
  ACCURACY.md states anything but the published value, or when a
  "max N ULP" phrase carries no `<!-- claim: id -->` marker. So a gate
  change edits the table, and a contract change edits the table and every
  marked statement, in one commit. A known wrong statement names its
  issue on the marker or row (`#76`) and stays reported until that row
  corrects it.
- **Every kernel threshold is a registered seam with populated buckets**
  (#82 T2). Each threshold a kernel compares against (a data-table
  constant, a region edge, a saturation or clamp level) is a SEAMS entry
  in its hunt family. `tools/hunt/seam_audit.py` must report rows within
  64 ulp of it and in a 5% band on each side. A seam whose coordinate
  needs the router's orientation or an expression carries `audit_f`. A
  domain edge names the one side that exists (`sides`). A threshold on a
  loop-internal quantity names the census route that marks it (`route`)
  or, failing that, states why no row can carry it (`internal`). A new
  kernel constant gets its SEAMS entry and strata in the same commit, and
  the audit exits 0.
- **Every kernel route carries a census marker** (#82 T7,
  `src/route_census.h`). A router region, a sub-map branch, a rare-path
  block, a saturation or clamp, or a special-value fixup gets
  `CORVUS_ROUTE(d, "family/route", mask)`. A block that runs when any lane
  is in a region opens `CORVUS_ROUTE_SCOPE(d, region)`. Both are empty
  outside a census build. `tools/hunt/route_census.py` must report every
  route exercised by a reference row, or by a witness in
  `tools/hunt/route_witnesses.txt` where no certified row can be stored,
  and no row whose region differs from the hunt's router replica. A
  route nothing can reach carries `// ROUTE-UNREACHABLE: <argument>` on
  the line above, and that argument is the claim the census records.
  "Unreachable" without an argument is a gap. A kernel change that adds,
  removes or re-routes a branch reruns the census in the same commit.
- Where the kernel carries more than working precision, the reference file
  carries a double-double pair and the test measures relative error below
  the last bit of a double; rounding first would hide what is being
  tested.

## Generators and reference sets

Generators need mpmath in a throwaway venv (network for pip only):
```sh
python3 -m venv /tmp/mpv && /tmp/mpv/bin/pip install mpmath
/tmp/mpv/bin/python tools/gen_erf_table.py        > src/erf_data.inc
/tmp/mpv/bin/python tools/gen_erfc_tail_poly.py   > src/erfc_tail_data.h
/tmp/mpv/bin/python tools/gen_erf_reference.py    > tests/data/erf_reference.txt
/tmp/mpv/bin/python tools/gen_erfc_reference.py   > tests/data/erfc_reference.txt
/tmp/mpv/bin/python tools/gen_exp_table.py        > src/exp_dd_data.inc
/tmp/mpv/bin/python tools/gen_exp_dd_reference.py > tests/data/exp_dd_reference.txt
/tmp/mpv/bin/python tools/gen_log_table.py        > src/log_dd_data.inc
/tmp/mpv/bin/python tools/gen_log_dd_reference.py > tests/data/log_dd_reference.txt
/tmp/mpv/bin/python tools/gen_lgamma_data.py      > src/lgamma_data.h
/tmp/mpv/bin/python tools/gen_lgamma_reference.py > tests/data/lgamma_reference.txt
/tmp/mpv/bin/python tools/gen_erfinv_data.py      > src/erfinv_data.h
/tmp/mpv/bin/python tools/gen_erfinv_reference.py
/tmp/mpv/bin/python tools/gen_dd_special_data.py  > src/dd_special_data.h
/tmp/mpv/bin/python tools/gen_gamma_data.py       > src/gamma_data.h
/tmp/mpv/bin/python tools/gen_gamma_reference.py
/tmp/mpv/bin/python tools/gen_beta_data.py        > src/beta_data.h
/tmp/mpv/bin/python tools/gen_beta_reference.py
/tmp/mpv/bin/python tools/gen_digamma_data.py     > src/digamma_data.h
/tmp/mpv/bin/python tools/gen_digamma_reference.py > tests/data/digamma_reference.txt
/tmp/mpv/bin/python tools/gen_trigamma_data.py    > src/trigamma_data.h
/tmp/mpv/bin/python tools/gen_trigamma_reference.py > tests/data/trigamma_reference.txt
/tmp/mpv/bin/python tools/gen_gammainv_data.py    > src/gammainv_data.h
/tmp/mpv/bin/python tools/gen_gammainv_reference.py
/tmp/mpv/bin/python tools/gen_betainv_data.py     > src/betainv_data.h
/tmp/mpv/bin/python tools/gen_betainv_reference.py
/tmp/mpv/bin/python tools/gen_bessel_data.py      > src/bessel_data.h
/tmp/mpv/bin/python tools/gen_bessel_reference.py
/tmp/mpv/bin/python tools/gen_lbeta_reference.py
/tmp/mpv/bin/python tools/gen_dd_special_gates.py
/tmp/mpv/bin/python tools/gen_exp_reference.py    > tests/data/exp_reference.txt
/tmp/mpv/bin/python tools/gen_expm1_reference.py  > tests/data/expm1_reference.txt
/tmp/mpv/bin/python tools/gen_log_reference.py    > tests/data/log_reference.txt
/tmp/mpv/bin/python tools/gen_log1p_reference.py  > tests/data/log1p_reference.txt
/tmp/mpv/bin/python tools/gen_log1pmx_reference.py > tests/data/log1pmx_reference.txt
/tmp/mpv/bin/python tools/gen_trig_table.py       > src/trig_data.h
/tmp/mpv/bin/python tools/gen_trig_ph_table.py    > src/trig_ph_data.inc
/tmp/mpv/bin/python tools/gen_trig_reference.py --fn cos > tests/data/cos_reference.txt
/tmp/mpv/bin/python tools/gen_trig_reference.py --fn sin > tests/data/sin_reference.txt
```
`gen_erfinv_reference.py` writes both `tests/data/erfinv_reference.txt` and
`tests/data/erfcinv_reference.txt` directly (two output files, so no `>`
redirection) rather than printing one file to stdout; `gen_gamma_reference.py`
likewise writes its three files directly (`gamma_p`/`gamma_q`/`dd_special`
reference — the last gates `Log1pmxDd`, which lives in `src/dd_special-inl.h`
but keeps its reference generation in the gamma generator because it shares
the seeded rng stream with the P/Q point sets; carving it out would silently
change every point). The gamma reference oracle has two non-obvious rules baked in —
compute the SMALL side of P/Q directly (never 1 − a near-1 value), and use
the exact-asymptotic oracle rather than mpmath's gammainc for a > 1e4
(mpmath's regularized lower hangs or fails to converge at large a) — both
documented at the enforcement sites in the generator.
`gen_beta_reference.py` writes both beta reference files directly
(checkpointed and resumable — re-run until it writes the files), and any
beta reference regeneration MUST end with a clean
`tools/verify_beta_reference.py` pass before the files are trusted: the
harness is oracle-independent and carries a baked-in negative control
(known-bad rows that must be rejected, exit 2 otherwise) — the
oracle-trust doctrine's enforcement point (see below).
`gen_gammainv_reference.py` and `gen_betainv_reference.py` write their
reference files directly (checkpointed/resumable) with per-row bracket
certification and baked-in negative controls — same exit-2 doctrine.
`gen_bessel_reference.py` and `gen_lbeta_reference.py` likewise write
their files directly (layered-dps oracles, no bracket certification —
both functions have trusted single-argument mpmath baselines).
`gen_dd_special_gates.py` writes the two dd_special gate sets
(`tests/data/expm1_dd_reference.txt`, `tests/data/log1pmx_ulo_reference.txt`)
directly; run it from the repo root.

**Replay self-checks (binding, both rules paid for in shipped defects):**
- Every generator replay/self-check samples DOMAIN BOUNDARIES with
  edge-refined, bit-stepped points — uniform or random grids miss worst
  points that sit within ~1e-10 of an interval edge (coherent Chebyshev
  coefficient rounding puts them there), and under-pin dd-lead counts.
- A replay sim must model UNFUSED MulAdd semantics as well as FMA, and
  must replay EVERY shipped assembly (scaled and unscaled) — non-FMA
  tiers (SSE4/SSSE3/SSE2) are first-class, and FMA-only validation is
  the "assert the tier, never assume it" trap in numerical form.
- A truncation/rounding budget proven relative to a COMPONENT's own
  scale is void once the consuming assembly cancels below it — required
  accuracy is set by the result's cancellation depth, not the
  component's.
- A stratum aimed at a STRUCTURAL seam must also carry FULL-MANTISSA
  rows across the seam's binades (paid for in a shipped log1p defect
  its gate could not see): power-of-two bit-neighborhood anchors probe
  the regime BORDER but have near-empty mantissas, for which multiply/divide
  chains are exact by construction — they cannot see the arithmetic's
  rounding, and a 0-ULP pin over such rows proves nothing about it.
  Corollary: "expected ≈ X; pin to measured" is only as strong as the
  reference set's power to FALSIFY — before pinning a headline gate,
  ask what population would trip it if the kernel were wrong, and
  check that population is in the set.
- A self-check's sample must never pass through a truncating global
  cap: `(arm_a + arm_b)[:N]` silently starves every later
  arm once an early arm grows. Cap per arm if at all, and print
  per-arm counts so the stderr line states what actually ran.

Reference files and generated tables are checked in; regenerate only when
the method or point selection changes, and re-run the ULP tests after.
A resumable generator's checkpoint signature must bind to the POINT
IDENTITIES (a bits-digest), not just the count: an edit that preserves N
replays stale oracle values under new point identities — caught live
2026-08-12 when a b-column swap in the pb-corner family kept N = 786 and
the first re-run served b = 1e20 values as b = 1e30 rows.
Table generators self-check on every run and exit non-zero rather than emit
a table that misses its error budget — `gen_exp_table.py` re-derives the
whole budget (reduction exactness, polynomial truncation, table dd error)
onto stderr. Trust that line over any claim in a comment.

Two mechanism rules for every generator (tool comments cite them as
"AGENTS.md"):
- **Each function sets its own mpmath `dps` on entry and restores it on
  exit**, and never relies on the ambient value: a precision left behind
  by another function changes the digits computed with no error.
- **Each reference generator has its own fixed seed and shares no rng
  stream with another.** On a shared stream, a change to one generator's
  point count moves every later point of the other (the reason
  `Log1pmxDd`'s reference stays in the gamma generator, above).

**Oracle-trust doctrine:**
reference-oracle construction for a function WITHOUT a trusted library
baseline is FRONTIER work. References are trusted only after independent
verification — a separate harness with baked-in negative controls
(tools/verify_beta_reference.py is the pattern) or per-row certification
designed at the frontier (the gammainv bracket-certification pattern).

## Model & effort routing

Hints for agent harnesses (sub-agent partitioning) and for flagging when
to switch model/effort — derived from how this project was actually built
(scaffold, facade, erf/erfc kernels, and governance were Fable 5 at high
effort; much of the surrounding work did not need that).

**High effort, frontier model** — wrong judgment is expensive to discover:
- New function/kernel design: approximation method choice (table vs
  polynomial vs rational), region splits, interval and degree selection,
  series length — and the error-budget analysis justifying them
  (cancellation, relative-vs-absolute error metrics, exactness arguments:
  Sterbenz, Fast2Sum, Dekker, FMA dependence).
- Diagnosing accuracy regressions from symptom to root cause (precedents:
  the erfc series-truncation metric mismatch; the non-FMA MulSub
  zero-residual hazard — both multi-step numerical reasoning).
- Reference-oracle construction wherever no trusted library baseline
  exists (precedent: the beta oracle — mpmath betainc returns
  internally-consistent garbage in whole parameter regions, and six
  oracle defect classes cost more sessions than the kernel itself;
  "it's just a generator script" was the misjudgment that caused it).
- Public API changes, facade/seam design, governance and policy decisions.

**Default effort, mid-tier model** — pattern-following with judgment:
- Implementing a function whose design is settled, through the
  established pipeline (generator → kernel via ops:: → smoke test →
  reference set → ULP gate → bench).
- New tests/generators/benches copying existing patterns; CMake/CI
  adjustments within documented policy.

**Low effort / small model** — documented recipes and mechanical edits:
- Running the per-tier validation recipe on another machine and recording
  the results in ACCURACY.md.
- Regenerating tables/references unchanged; renames; badge/link fixes;
  project bookkeeping after decisions are made.

**Escalate** (or flag a model/effort switch to the user) the moment a
recipe task surfaces a decision: a ULP gate trips, measured values differ
across tiers, a fit misses its target, or Highway behaves contrary to
assumptions. **De-escalate** (flag it) when a high-effort session reaches
pure execution of a settled plan — don't spend frontier effort on rote
work.
