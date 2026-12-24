# corvus — Numerical Doctrine

These are the maintainer notes for corvus's numerical work: how kernels are
built, the floating-point hazards they must avoid, and how tests, generators and
reference sets earn trust. The rules bind any change to a kernel, a generator, a
reference file or a bound, whoever or whatever writes it.

The notes are written for people. Each section also stands alone, so that a
coding agent working under a maintainer's direction can load the part it needs
through the reading map in [AGENTS.md](../AGENTS.md).

| For | Read |
|---|---|
| Writing or changing a kernel | Kernel construction; Numerical hazard rules |
| Adding or changing a test, gate or bound | Test doctrine |
| Regenerating a table or reference file | Generators and reference sets |
| Deciding how much reasoning a task needs | Choosing effort for AI-assisted work |
| Machines, builds, tier capping, CI | [ENVIRONMENT.md](ENVIRONMENT.md) |

Two terms recur. *dd* is double-double, a value held as the exact sum of two
doubles. A *tier* is one SIMD instruction set that Highway compiles for. Source
comments that cite "AGENTS.md" for a rule not stated there mean this file.

## Kernel construction

### Translation units and dispatch

- **The translation unit is the sharing boundary, not one symbol per file.**
  Functions that use the same cores stay in one TU with several `HWY_EXPORT`s,
  because splitting them would instantiate every core twice per target. `erfinv`
  and `erfcinv` are the pattern. Split a family only when its dependencies differ
  materially: `erf.cpp` stays free of `erfc`'s dd, `exp_dd` and tail data, so a
  consumer that links only `erf` pulls in only `erf.o`.
- **Per-target pattern.** `HWY_TARGET_INCLUDE` and `foreach_target.h`; the kernel
  in `corvus::HWY_NAMESPACE`, written against `ops::`; then an `HWY_ONCE` section
  with `HWY_EXPORT` and the public wrapper.
- **Call `HWY_DYNAMIC_DISPATCH` from inside `namespace corvus`.** With a single
  compiled target, such as the SSE2 cap, Highway collapses it to `N_SSE2::FUNC`,
  and a globally qualified call then names a namespace that does not exist. It
  compiles at every other tier, so only the cap sweep catches it.
- **A dispatched function takes pointers and scalars, never a small aggregate by
  value.** Under the Windows x64 convention an aggregate over 8 bytes travels as a
  pointer to a copy. Copying a `std::span` is one 16-byte load of two 8-byte
  stores, which cannot be forwarded, so each call waits for the one before it and
  a loop of one-value calls runs about twice as slowly. The public wrappers keep
  `std::span`; every `Impl` takes `(const double*..., double*, size_t)`.
- **The same stall hits any wide or masked load from memory the caller has just
  written.** The driver therefore assembles a short tail in registers, and a span
  of one skips the tail (`src/driver-inl.h`). `tests/test_span1.cpp` holds the
  results equal. This is corvus's instance of rule 7 in OldCrow/standards
  PERFORMANCE-MEASUREMENT.md.
- **Every public wrapper starts with `detail::FpEnvGuard guard;`**
  (`src/fp_env.h`), and a scalar entry point also passes each argument and its
  result through `detail::Fence`. Without them a caller running with
  flush-to-zero on gets wrong results. A new public function needs both forms, and
  a row in each table that lists the functions by name: `tests/test_fp_env.cpp`
  and `tests/test_edge_paths.cpp`. Neither finds a function it is not told about.

### Outlining

- **Outline heavy kernels from day one.** Region cores and the per-lane driver of
  any non-trivial family are `HWY_NOINLINE`; gamma and erfinv are the pattern.
  MSVC's optimizer is superlinear in function size, and the driver inlines at each
  of an export's three call sites (one value, full vector, tail). One fully
  inlined TU took cl.exe 15 to 17 minutes and killed the CI job twice; outlining
  brought the whole library to about 4 minutes. With contraction off, outlining
  cannot change a bit. Verify it anyway: the ULP tables must compare equal.
- **Hot per-vector regions use `CORVUS_OUTLINE`** (`src/ops-inl.h`):
  `HWY_NOINLINE` under MSVC, inlined elsewhere, because a call per 2-lane vector
  cost NEON `cos` and `sin` 1.6×. `lgamma`'s, `erf`'s and `erfc`'s cores use it.
- **Rare-path regions behind an `AllFalse` or `AllTrue` skip stay
  `HWY_NOINLINE`** on every compiler.
- **Keep small hot helpers inline.** Outlining `erfinv`'s central polynomial cost
  0.5 to 0.7 ns per element on a 3 ns path, with no useful gain in build time. The
  thin elementary wrappers (`ExpVec`, `LogVec`, `CosVec`, `SinVec`) are exempt for
  the same reason: each only composes a fast path, an `AllTrue` check and a dd
  fallback that is itself outlined. The exemption ends the moment one of their TUs
  shows up in a slow-build report.
- **Drivers live in `src/driver-inl.h`** (`DriveUnary`, `DriveBinary`,
  `DriveTernary`). Each family's exported `Impl` is a dispatch-table root that is
  never inlined, so there is one outlined driver per family per target.
- MSVC also gets `/d2ReducedOptimizeHugeFunctions` on the four heaviest TUs
  (`gamma.cpp`, `beta.cpp`, `gammainv.cpp`, `betainv.cpp`). clang-cl rejects `/d2`
  flags, so only real MSVC takes it.

### Code that fails only on some targets

- **Aggregate-initialize a struct with vector members at every construction site,
  and write a per-target helper as a free function, not a lambda.** A generated
  default constructor, like a closure's `operator()`, is instantiated outside the
  per-target attribute region, and `NEON_BF16` then refuses to inline `Vec128`'s
  constructors into it. The build fails, but only on an Apple core with BF16, so
  it passes on the M1. `BetaInvCtx` and `BetaInvFwdOut` in `src/betainv-inl.h` are
  the examples.
- **A rare-path constant stays behind a branch.** An unconditional select of a
  special value (`IfThenElse(mask, Set(d, c), res)`) compiles on the AVX-512
  targets to a merge-masked load of the constant. With an all-false mask it reads
  nothing, so it never maps the constant's page, and while that page is unmapped
  every execution takes a slow path: about 90 ns a vector on Zen 4 under Windows.
  Whether it bites depends on where the linker put the constant, so two programs
  with the same machine code differ. Test once whether any lane can be special and
  skip the block; inside it, run each select only when its mask has a lane.
  `tests/test_masked_const.cpp` is the guard. The mechanism is inferred from
  on/off experiments, not from hardware counters, and other kernels still carry
  the shape (#134). This is rule 8 of the same standard.

### Shared layers

- **Double-double primitives** live in `src/dd-inl.h` (Fast2Sum, TwoSum, TwoProd,
  DdAdd, DdMul, DdRecip, DdSqrt, DdRecipDd), written against `ops::`. Exact
  residuals go through `ops::ProdLow`, never a bare `MulSub`, for the same
  FMA-capability reason as `ops::SquareLow`.
- **Shared dd specials** live one layer up in `src/dd_special-inl.h`
  (`Log1pmxDd`, `Expm1Dd`). Gamma, beta, their inverses and the public `expm1` and
  `log1pmx` use them; `test_dd_special` gates them.
- **Internal transcendental cores** (`src/<fn>_dd-inl.h`: `exp_dd`, `log_dd`)
  return mantissa and exponent, so that a consumer folds in its own factors before
  the power-of-two scaling rounds anything. That keeps a subnormal result at one
  rounding.
- **Highway's `contrib/math` never backs a public function.** Its documented
  bounds (Log 4 ULP; Sin and Cos 3 ULP, only for |x| ≤ 39000; no Pow) are looser
  than corvus's. Internal use through the facade is allowed where the consuming
  kernel's audited budget absorbs a ~1-ULP transcendental: `op::Exp` in the
  Newton and Picard steps of gammainv and betainv, and in erfinv's mid-region
  Halley slope. That use is part of those kernels' measured bounds.

## Numerical hazard rules

### One code path

- Vector and tail run the same kernel, on a padded vector or one broadcast value
  (`src/driver-inl.h`). There is never a scalar libm fallback for the tail.

### FMA and exact residuals

- **Contraction is off project-wide** (`CORVUS_FP_FLAGS`). The dd exactness proofs
  assume IEEE operations as written. Fusion is requested in source
  (`ops::MulAdd`), never inferred by the compiler.
- **Any operation whose correctness depends on fusion is capability-guarded in the
  facade.** An example is the exact residual fma(a, b, −fl(a·b)). Highway emulates
  `MulAdd` and `MulSub` as multiply-then-add on SSE2, SSSE3 and SSE4, which
  silently zeroes exact residuals. See `ops::SquareLow`.

### Range limits of the non-FMA residual

- **The ceiling is 2^996.** The fallback in `ops::SquareLow` and `ops::ProdLow` is
  Dekker's split, whose intermediate a·(2^27+1) overflows for |a| > 2^996
  (~6.7e299). A kernel whose operands can reach that range scales by a power of
  two first and back afterwards. That is exact and linear in the operand, so it
  stays one code path for every target. `lgamma`'s Stirling product read as
  correct on every FMA target; only the capped SSE sweep exposed the overflow.
- **The floor is about 2^−968.** Once |a·b| falls below it, the residual is not
  representable on the 2^−1074 grid: Dekker's partial products round grossly on
  non-FMA tiers, and even a fused `MulSub` rounds it mildly. A dd primitive fed
  tiny operands prescales up by an exact power of two: `LogDdAny` by 2^600, and
  `DdDivDd` by 2^600 below a 2^−900 divisor. `DdSqrt` documents the floor instead,
  because no caller reaches it. A new caller that can must add the prescale.
- **Every Dekker-product site states its floor argument.** Each call of `TwoProd`,
  `DdMul`, `DdMulD`, `ProdLow` or `SquareLow` outside `dd-inl.h` and `ops-inl.h`
  carries `// FLOOR: <operand range, and the predicate, clamp or prescale that
  guarantees it>`, on the call or once at the head of its function. "Operands are
  O(1)" counts only when it names the predicate that bounds them. An argument that
  proves false is a finding: fix it in the same change or file it. CI runs
  `tools/hunt/floor_lint.py --strict`. The rule exists because erfinv once fed
  subnormal y through `DdMulD` with no prescale and lost 2 ULP on SSE4 and SSE2.

### Masked-off lanes

- **Masked-off lanes still execute every operation, gathers included.** Scrub NaN
  and out-of-domain values from the input of any gather whose index derives from
  lane values, such as `erf`'s round(ac·256). Otherwise a discarded lane's NaN
  reaches the index or not by platform accident, and Highway's debug bounds assert
  can trip. An index that is bit-masked, like `log_dd`'s slot, is bounded by
  construction. `erfc.cpp`'s NaN mask and erfinv's `HalleyMid` are the pattern.
- **Highway 1.4.0's `Min`, `Max` and `ConvertTo` disagree across ISAs on NaN:**

  | | x86 | A64 |
  |---|---|---|
  | `Min(NaN, c)` | c | c |
  | `Min(c, NaN)` | NaN | c |
  | `ConvertTo(NaN)` | INT64_MIN | 0 |

  x86 `minpd` and `maxpd` return the second operand; A64 uses `fminnm` and
  `fmaxnm`, which return the number from either side.

### Copied code

Several kernels carry deliberate copies of another's logic. A copy passes its own
gates while it drifts, because each family's gates measure only that family's
bound. Twice a fix missed a copy that later proved wrong. So:

1. Every copied site carries `// TWIN: <file> <function or block>` naming its
   source, and the source names each copy back. A call into shared code is not a
   twin; a re-implementation of the same steps is.
2. A fix greps the changed pattern and the TWIN markers, then fixes each twin in
   the same change or files an issue that names it. The commit message lists the
   twins and what happened to each.
3. Claims have twins too. Where `docs/ACCURACY.md` states the same mechanism or
   bound for two families, each statement carries
   `<!-- TWIN: "<section>", <paragraph> -->` naming the other, and a correction
   reaches both in one change.

## Test doctrine

### Shape and registration

- **Smoke-test lengths are not multiples of the lane count**, so the tail path
  runs. Every ULP gate also evaluates its reference set as two calls of lengths
  N−3 and 3, so the tail runs on every tier whatever the row count.
- **Tests are registered in dependency order**: dd cores first, then each family
  after the cores it consumes. A shared-core regression then fails under its own
  name, not a consumer's. Within that constraint a new family goes at the end.
- **A new function family goes into all four gating lists, in its dependency
  position**: `tests/CMakeLists.txt`, the three `ULP report` steps in
  `.github/workflows/ci.yml`, the `$gates` array in `tools/sweep_tiers.ps1`. ctest
  finds new tests by itself; the reports and the sweep silently omit anything not
  added.
- **The bench lists are a fifth, non-gating enumeration**: the default `-Targets`
  array in `tools/quiet_bench.ps1` and the `TARGETS` default in
  `tools/quiet_bench.sh`. A new family's `bench_*` goes in both. `bench_span1` and
  `bench_cold` measure caller shapes, not a family, and stay out, as do component
  benches.
- **A test of an internal kernel uses `corvus_kernel_test_target()`.** It compiles
  the kernel header through `foreach_target`, links `hwy::hwy`, adds the source
  root and applies `CORVUS_HWY_TARGET_DEFS`, so the test sees the library's target
  set. Such a test also asserts that its own target equals
  `corvus::active_target()`.

### Gates and bounds

- **Every public ULP gate also gates real error** (method in ACCURACY.md,
  Methodology). Regenerating a reference file means re-annotating it
  (`python tools/hunt/annotate.py <key>`, which fails on any row that is not
  correctly rounded) and re-measuring its pins
  (`python tools/hunt/pins.py --write`, then review the diff). Never raise a pin
  to absorb a regression. A pin above the contract ceiling names its issue, and
  only the fix lowers it.
- **Every bound has one statement.** `tests/data/bounds.txt` carries each gated
  region's enforced bound and its published contract. The gates fail on any bound
  the table does not hold (`CheckBound` in `tests/ulp_utils.h`). The
  `claims_check` test fails when a marked claim in README, USER-GUIDE, corvus.h or
  ACCURACY.md states anything but the published value, or when a "max N ULP" phrase
  in the first three carries no `<!-- claim: id -->` marker. A gate change edits
  the table; a contract change edits the table and every marked statement, in one
  commit. A known wrong statement names its issue on the marker or row and stays
  reported until it is corrected.
- **`tests/test_guards.cpp` checks what the reference sets cannot reach**: scalar
  equals span, sign and range, beta's reflection symmetry, and the inverse bracket
  over seeded grids. An open defect that the grids reach is a strict known-defect
  band tagged with its issue. The test fails on any failure outside the bands and
  on a band that stops failing, so a fix deletes its own band. Never widen a band
  to absorb a new failure; file an issue.
- **Where a kernel carries more than working precision**, the reference file
  carries a dd pair and the test measures relative error below the last bit of a
  double. Rounding first would hide what is being tested.

### Coverage

- **Every public reference file carries the hunt strata**: seam neighborhoods and
  full-mantissa bands, subnormal inputs and outputs, dense fills, rows within 1/32
  ulp of a midpoint, and extreme cross-products. `tools/hunt/strata_append.py`
  draws them from the definitions the hunt runs. A new seam or stratum goes into
  its hunt family and reaches the gates through a `--replace` run.
- **`tests/data/ref_counts.txt` fixes every file's row count per stratum.**
  `LoadRef` fails on any difference, so a generator change that adds or drops rows
  updates the counts in the same commit (`strata_append.py --count FILE`).
- **A row that breaks a published bound sits in a `deferred:#NN` section** that
  names its issue: counted, not gated. The fix deletes the section header, after
  showing the gate fail with `CORVUS_REF_DEFERRED=1`.
- **Every kernel threshold is a registered seam with populated buckets.** Each
  threshold a kernel compares against (a data-table constant, a region edge, a
  saturation or clamp level) is a SEAMS entry in its hunt family, added with its
  strata in the same commit as the constant. `tools/hunt/seam_audit.py` must exit
  0, which means it finds rows within 64 ulp of the threshold and in a 5% band on
  each side. The entry's options:

  | Option | Use |
  |---|---|
  | `audit_f` | the coordinate needs the router's orientation or an expression |
  | `sides` | a domain edge has only one side |
  | `route` | a loop-internal quantity is marked by this census route |
  | `internal` | why no row can carry the threshold |

- **Every kernel route carries a census marker** (`src/route_census.h`). A router
  region, sub-map branch, rare-path block, saturation, clamp or special-value
  fixup gets `CORVUS_ROUTE(d, "family/route", mask)`. A block that runs when any
  lane is in a region opens `CORVUS_ROUTE_SCOPE(d, region)`. Both are empty
  outside a census build. `tools/hunt/route_census.py` must report every route
  exercised by a reference row, or by a witness in
  `tools/hunt/route_witnesses.txt` where no certified row can be stored, and no
  row whose region differs from the hunt's router replica. A change that adds,
  removes or re-routes a branch reruns the census in the same commit.
- **A route nothing can reach** carries `// ROUTE-UNREACHABLE: <argument>` on the
  line above. "Unreachable" without an argument is a gap.

## Generators and reference sets

Generators need mpmath in a throwaway venv. Only pip needs the network.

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

**What the commands do not show:**

- Generators without a `>` write their files themselves.
  `gen_erfinv_reference.py`, `gen_gamma_reference.py`, `gen_beta_reference.py`,
  `gen_gammainv_reference.py` and `gen_betainv_reference.py` each write more than
  one. `gen_dd_special_gates.py` writes `tests/data/expm1_dd_reference.txt` and
  `tests/data/log1pmx_ulo_reference.txt`; run it from the repo root.
- The gamma generator also writes the `dd_special` reference, which gates
  `Log1pmxDd`. It shares a seeded rng stream with the P/Q point sets, so moving it
  out would silently change every point.
- The gamma oracle computes the small side of P/Q directly, never 1 minus a
  near-1 value. For a > 1e4 it uses the exact-asymptotic oracle, because mpmath's
  regularized lower gamma hangs or fails to converge at large a.
- The beta, gammainv and betainv reference generators are checkpointed. Re-run
  them until they write their files.
- **Every beta reference regeneration ends with a clean
  `tools/verify_beta_reference.py` pass**, before anyone trusts the files. The
  harness is independent of the oracle and must reject its built-in known-bad rows,
  or it exits 2. The gammainv and betainv generators certify each row by bracket
  and carry the same kind of negative control.
- The Bessel and lbeta oracles are layered-precision mpmath with no bracket
  certification, because both have trusted single-argument baselines.

### Rules for every generator

- **Regenerate only when the method or the point selection changes**, and re-run
  the ULP tests afterwards. Reference files and tables are checked in.
- **Trust the printed budget over any comment.** Table generators self-check on
  every run and exit non-zero rather than emit a table that misses its budget.
- **Each function sets its own mpmath `dps` on entry and restores it on exit.** A
  precision left behind by another function changes the digits with no error.
- **Each reference generator has its own fixed seed and shares no rng stream with
  another.** On a shared stream, a change to one generator's point count moves
  every later point of the other.
- **A checkpoint signature binds to the point identities** (a digest of their
  bits), not to the count. An edit that keeps the count otherwise replays old
  oracle values under new points.

### Replay self-checks

- **Sample domain boundaries with edge-refined, bit-stepped points.** Coherent
  rounding of Chebyshev coefficients puts the worst points within ~1e-10 of an
  interval edge, where uniform and random grids miss them.
- **Model unfused `MulAdd` as well as FMA, and replay every shipped assembly**,
  scaled and unscaled. SSE4, SSSE3 and SSE2 are first-class tiers.
- **Set the accuracy a component needs from the result's cancellation depth.** A
  budget proven relative to a component's own scale is void once the consuming
  assembly cancels below it.
- **A stratum aimed at a structural seam also carries full-mantissa rows across
  the seam's binades.** Power-of-two neighborhoods probe the border, but their
  mantissas are nearly empty, so multiply and divide chains are exact on them and
  a 0-ULP pin over them proves nothing about rounding. A log1p defect once shipped
  behind such a gate.
- **Before pinning a headline gate, ask what population would trip it if the
  kernel were wrong**, and check that the set holds it.
- **Never pass a self-check's sample through a global cap.** `(arm_a + arm_b)[:N]`
  silently starves the later arms once an early one grows. Cap per arm, if at all,
  and print per-arm counts.

### Trusting an oracle

Building a reference oracle for a function without a trusted library baseline is
the hardest work in the project. References are trusted only after independent
verification: a separate harness with built-in negative controls
(`tools/verify_beta_reference.py` is the pattern), or certification of every row
(the gammainv brackets are the pattern).

## Choosing effort for AI-assisted work

Maintainers use AI coding assistants on corvus. The assistant works to the same
rules as anyone else, its changes pass the same gates, and a maintainer decides
what is merged. This section helps the person or agent planning a task to choose
how capable a model it needs, from how the project was actually built.

**High effort, frontier model.** Wrong judgment here is expensive to discover:

- Designing a new function or kernel: the approximation method, region splits,
  intervals, degrees and series lengths, and the error budget that justifies them.
- Diagnosing an accuracy regression from symptom to root cause.
- Building a reference oracle where no trusted baseline exists. mpmath's `betainc`
  returns internally consistent garbage in whole parameter regions, and the beta
  oracle's defects cost more sessions than its kernel.
- Changes to the public API, the facade, governance or policy.

**Default effort, mid-tier model.** The work follows a pattern, with judgment:

- Implementing a function whose design is settled: generator, kernel through
  `ops::`, smoke test, reference set, ULP gate, bench.
- New tests, generators and benches that copy an existing pattern; CMake and CI
  changes within documented policy.

**Low effort, small model.** Documented recipes and mechanical edits:

- Running the per-tier validation recipe on another machine and recording the
  result in ACCURACY.md.
- Regenerating tables or references unchanged; renames; badge and link fixes;
  bookkeeping after decisions are made.

**Escalate** the moment a recipe task surfaces a decision: a ULP gate trips,
measured values differ across tiers, a fit misses its target, or Highway behaves
contrary to assumptions. **De-escalate** when a high-effort session reaches pure
execution of a settled plan. An agent says so and lets the maintainer decide.
