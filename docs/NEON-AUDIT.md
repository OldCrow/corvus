# NEON audit: ISA-divergent semantics, FP contraction, two-lane tails, first-call races

Machine M (Apple M1, arm64, 4 P + 4 E cores, no BF16), AppleClang, Highway 1.4.0
(Homebrew system install), corvus v1.2.1 at `00f1ca2`. Run 2026-12-20 from worktree
`audit-neon-336e11`, committed on branch `claude/audit-neon-336e11`. Scope: the four ARM-unique items of
`docs/AUDIT-BRIEF-PLACEMENT-SIMD-THREADING.md` that need no probe harness from Z. The full
Part 1 NEON edge sweep and all timing are NOT in this report.

CONFIRMED = object, code or probe evidence. INFERRED = reasoned from source, not executed.

**Merged to `main` in v1.3.0 (#130), with two corrections marked
[CORRECTED].** Z's comparison of this report's edge dump with its own
seven x86 tiers, and the evidence for both corrections, are in
`docs/PLACEMENT-SIMD-THREADING-AUDIT.md` §3.5 and §3.6. The probes, patches
and dumps under `audit-neon/` stay on branch `claude/audit-neon-336e11`
(`f3884b6`); paths below are relative to that branch.

Tier: every result below ran with dispatch on `NEON` (`corvus active SIMD target: NEON`;
`CORVUS_EXPECT_TARGET=NEON ctest` passed 41/41). Highway compiled both `N_NEON` and
`N_NEON_BF16` slices into the library (`nm`), but this M1 dispatches `NEON`, so the BF16
slice was built and never run.

## 1. Summary

**No wrong result, no tier or ISA disagreement, no race, no contraction found.** One
documentation error and four coverage limits are recorded below.

| Item | Answer |
|---|---|
| 1. NaN / ±0 / range semantics | Highway 1.4.0 NEON `Min`/`Max` are **FMINNM/FMAXNM (NaN-ignoring), not FMIN/FMAX**. The brief and `NUMERICAL-DOCTRINE.md:136-137` say "propagates"; that is wrong (F1). NEON, an x86-semantics emulation (x86 `MINPD`/`MAXPD` operand rule, x86 `ConvertTo` NaN/range rule) and a NaN-propagating control give **bit-identical** outputs on 16,969 edge tuples and 2.7M random points; ASan sees no out-of-bounds gather in any of them. |
| 2. FP contraction | Every corvus-owned TU that matters has `-ffp-contract=off`. LLVM IR of all 19 library TUs has zero `llvm.fmuladd` and zero `contract` flags; the object's FMLA/FMLS count equals the IR's `llvm.fma` call count in every TU, and there is no scalar FMADD/FMSUB/FNMADD/FNMSUB. On this compiler the flag is also redundant for kernels (control, F2). |
| 3. Two-lane tails | NEON has no multi-element tail: after full 2-lane vectors at most **one** element remains, and it takes the span-of-one path (`ld1r.2d` broadcast, `str d`). 0 mismatches across all 27 functions at sizes 1-9, a 1,001-element long span, 100,001-element spans, chunked 1..5, out of place and in place, on edge and random data. |
| 4. Concurrent first calls | 0 TSan reports and 0 result mismatches in 900 fresh TSan processes (4-16 threads, dispatcher reset every round) and 2,500 fresh uninstrumented processes (8 and 32 threads). Highway's dispatcher state is one `std::atomic<int64_t>` (seq_cst). |

Doctrine consequence: x86 and NEON do disagree on `Min`/`Max` and `ConvertToInt` for NaN and
±0 operands (F1, table in section 3.1), but corvus's kernels scrub NaN before every gather
and mask every out-of-range integer, so the disagreement never reaches a result or an index.
That holds on the probed corpus; it is not a proof for every site (section 5).

## 2. Findings, most severe first

### F1. Doctrine misstates NEON `Min`/`Max`; the real semantics differ from what the rule assumes (docs; CONFIRMED)

- Where: `docs/NUMERICAL-DOCTRINE.md:136-137` ("x86 minpd drops NaN, ARM fmin propagates
  it and fcvtzs(NaN) = 0"). The brief repeats it (`arm_neon-inl.h:3630`, `:3696`).
- Mechanism: Highway 1.4.0 on A64 maps `hn::Min`/`hn::Max` to `vminnmq_f64`/`vmaxnmq_f64`
  (`arm_neon-inl.h:3625`, `:3691`; the header comment says "IEEE minimumNumber"). FMINNM
  returns the number when exactly one operand is NaN, in either position, and orders
  -0 < +0. The library objects contain `fminnm`/`fmaxnm` and **no** `fmin`/`fmax`
  (`llvm-objdump` over all `build-neon-audit/CMakeFiles/corvus.dir/src/*.o`).
  x86 `_mm_min_pd(a, b)` (`x86_128-inl.h:5996`) returns **b** when either operand is NaN
  and when the operands compare equal (both zeros), so it ignores NaN only when NaN is the
  first operand and propagates it when it is the second.
- Probe (NEON, Highway 1.4.0, direct):
  ```
  Min(nan,1)=1  Min(1,nan)=1  Min(nan,nan)=nan  Min(+0,-0)=-0  Min(-0,+0)=-0
  Max(nan,1)=1  Max(1,nan)=1  Max(+0,-0)=+0     Max(-0,+0)=+0
  ConvertTo(NaN)=0  ConvertTo(1e30)=INT64_MAX  ConvertTo(-inf)=ConvertTo(-1e30)=INT64_MIN
  ```
  Source: `audit-neon` scratch `minmax.cpp` (reproduce with section 6).
- Change type: docs. Edit the doctrine bullet to: NEON `Min`/`Max` ignore NaN in either
  position and order signed zeros; x86 returns the second operand on NaN or equal zeros;
  `fcvtzs` saturates (NaN -> 0) while x86 `ConvertTo` gives INT64_MIN for NaN and negative
  overflow, INT64_MAX for >= 2^63. The rule it supports (scrub NaN before a value-derived
  gather) stays right and needed.
- Invalidates: nothing in `ACCURACY.md`.

Cross-ISA divergence table (INFERRED for x86 hardware, from Highway's x86 code; CONFIRMED
for NEON):

| Op | NEON (M1) | x86 (Highway x86_128-inl.h) | Same result? |
|---|---|---|---|
| `Min(NaN, c)` / `Max(NaN, c)` | c | c | yes |
| `Min(c, NaN)` / `Max(c, NaN)` | c | **NaN** | **no** |
| `Min(NaN, NaN)` | NaN | NaN | yes |
| `Min(+0,-0)`, `Min(-0,+0)` | -0 both | second operand | no |
| `Max(+0,-0)`, `Max(-0,+0)` | +0 both | second operand | no |
| `ConvertToInt(NaN)` | 0 | INT64_MIN (`x86_128-inl.h:11914-11921`) | **no** |
| `ConvertToInt(x >= 2^63)` | INT64_MAX | INT64_MAX (overflow fix) | yes |
| `ConvertToInt(x < -2^63)`, `-inf` | INT64_MIN | INT64_MIN | yes |
| `Round` (ties even) | FRINTN | ROUNDPD nearest-even | yes (INFERRED) |
| AVX10.2 `cvtts` path | n/a | not examined | INFERRED unknown |

### F2. `-ffp-contract=off` cannot bite NEON kernel code on AppleClang; the A/B check has no signal here (informational; CONFIRMED)

IR of `erf.cpp` and `trig.cpp` recompiled with `-ffp-contract=on` (the AppleClang default)
shows `llvm.fmuladd` count 0 and `contract` flags 0, the same as with `off`. Highway's NEON
`Mul`/`Add` are separate API calls, so clang's within-statement contraction never sees a
`a*b+c`. The flag is still correct and needed on GCC and the x86 compilers. For the
FP-contraction A/B in `numerical-defect-hunt` T5, AppleClang/NEON will always read
"bit-identical"; do not count it as evidence for GCC or MSVC. No action.

### F3. Coverage limits worth knowing (not defects)

1. **The tail-blend loop is dead on NEON.** `LoadTail`'s `k >= 1` blend
   (`src/driver-inl.h:104-107`) and `StoreTail`'s buffer copy never run with `m >= 2` on a
   2-lane target. `N_NEON::ErfImpl` keeps the `m > 1` branch as a `memcpy` call (`bl` at
   `0x13fc` in the object, never taken). The path that decides tail correctness on x86
   (W = 4, 8) is only testable there, so Z's result stands alone for it.
2. **`ops::LoadN`, `ops::StoreN` and `ops::FirstN`-as-store-mask are unused.** The driver
   never calls `hn::LoadN`/`StoreN` (`grep` over `src/`: only `ops-inl.h` defines them;
   `FirstN` is used once, in `LoadTail`). Brief item 5's masked-store question has no
   NEON answer because there is no masked store.
3. **Probe sensitivity.** The three `Min`/`Max` semantics agree on the corpus, so the
   corpus cannot tell which semantics a site depends on. It shows only that no site's
   result does (section 4.1). I ran no seeded-defect control for the Min/Max axis.
4. **`libhwy.dylib` is uninstrumented.** TSan sees corvus's inlined dispatch code
   (`ChosenTarget::Update`/`LoadMask`, atomics in the header) but not code inside the
   dylib (`SupportedTargets`). Highway documents `ChosenTarget` as thread-safe
   (`targets.h:340`); the dylib half is INFERRED safe.

## 3. Item detail

### 3.1 Item 1: ISA-divergent semantics

Inventory (CONFIRMED by `grep`): 133 `op::Min`/`op::Max` calls in `src/*-inl.h`, 8
`ConvertToInt` (`beta-inl.h:656`, `erf_core-inl.h:53`, `exp-inl.h:118`, `exp_dd-inl.h:126`,
`gamma-inl.h:401`, `lgamma-inl.h:197`, `trig-inl.h:140,260`), 25 `GatherIndex`, 21 `Round`.
`ConvertToInt` and `GatherIndex` sites, classified by reading the source:

| Site | Index source | Why in bounds on NEON and x86 |
|---|---|---|
| `erf_core-inl.h:53,56-58` | `round(ac*256)` | `ac = Min(ax, amax)` then explicit NaN scrub (`erf-inl.h:97-99`; `erfc-inl.h:76`); erfinv scrubs in `HalleyMid` (`erfinv-inl.h:205`). NaN first operand, so `Min` also scrubs it on both ISAs. |
| `exp-inl.h:118,134-136`, `exp_dd-inl.h:126,166-168` | `k` from `round(x/L)` | gather index is `And(ki, kExpN-1)`: in range for any integer, including NaN -> 0 / INT64_MIN. `exp_dd` also clamps `xh` first. |
| `log-inl.h:131-133`, `log_dd-inl.h:123-125` | bit-masked slot | bounded by construction (doctrine). |
| `lgamma-inl.h:193-208` | `round(...)` | `kf = Min(Max(kf, 0), N-1)`: NaN is the first operand, so it becomes 0 on both ISAs. |
| `trig-inl.h:136-152` | biased exponent | clamped in the double domain (`Min(Max(idx_d, 0), rows-1)`), NaN first operand. |
| `trig-inl.h:260` | `red.nq` | only `And`/`ShiftRight` of the value; never an address. |
| `beta-inl.h:656-658` (callers `:1916`, `betainv-inl.h:378`) | `k` | callers scrub dead lanes to `3.0` and `floor` it (`beta-inl.h:1894`, `betainv-inl.h:372`). |
| `gamma-inl.h:401` | constant `-400`/`0` | no lane value. |

`Min`/`Max` sites, by pattern (not site by site, not counted): many in beta, betainv and
gammainv combine 0/1 indicator vectors (`BetaInd`, `Ind`) as OR/AND, which cannot hold NaN;
the rest are clamps (`Min(x, c)`, `Min(Max(x, lo), hi)`) whose variable operand is first, and
`Max(x, floor)` guards. I did **not** classify each of the 133 sites individually.

Differential (CONFIRMED). `audit-neon/probe_edge.cpp` runs every public function (27) over
NaN (quiet, payload, negative, signaling), ±0, ±denormal-min, ±max-subnormal, ±DBL_MIN,
±DBL_MAX, ±inf, ±1±ulp, region edges, overflow/underflow thresholds, poles, k*pi/2 and
2^63-ish values: 152 values per unary function, 33 per binary, 13 per ternary, crossed.
Libraries compared, same inputs, `cmp` of the dumped result bits:

| Library | What it changes | Edge dump (16,969 tuples) | Random dump (27 x 100,001) |
|---|---|---|---|
| native NEON Release | none | reference | reference |
| native NEON + ASan + UBSan | instrumentation | identical | identical |
| x86 emulation (+ ASan/UBSan) | `Min`=`a<b?a:b`, `Max`=`a>b?a:b` (MINPD/MAXPD rule), `ConvertToInt` NaN/<-2^63 -> INT64_MIN, >=2^63 -> INT64_MAX | **identical** | **identical** |
| NaN-propagating control | `Min`/`Max` propagate NaN (FMIN rule) | **identical** | **identical** |

The x86-emulation tree is a scratch copy of the repo with only `src/ops-inl.h` patched
(patch: `audit-neon/ops-inl-x86emu.patch`; the NaN-propagating control is
`audit-neon/ops-inl-ctl.patch`); no tracked source file changed. The emulation reproduces
Highway's x86 code by reading it, so "x86 would do X" stays INFERRED; the claim that it
changes nothing is CONFIRMED for the emulated semantics.

Out-of-bounds gathers (CONFIRMED over the corpus). ASan sees no global-buffer-overflow in
NEON-native or x86-emulated runs (edge: 1.89M calls; random: 2.7M elements). Positive
control: a standalone `hn::GatherIndex` one element past a global array is reported by ASan
on this machine (`gctl.cpp`), so NEON `GatherIndex` is instrumented.

Documented specials (CONFIRMED). `audit-neon/speccheck.py` encodes every special stated in
`include/corvus/corvus.h` (erf/erfc ±0 and ±inf, lgamma poles and 1, 2, erfinv and erfcinv
limits and domain, gamma_p/q and beta_p/q degeneracies, digamma ±0 poles with signed zero
convention, trigamma double poles, Bessel specials with signed zero and infinities, exp,
expm1, log, log1p, log1pmx, sin, cos, gamma/beta inverse limits) and checks the NEON dump:
13,282 checks, 0 violations. `classcheck.py` compares erf, erfc, lgamma, exp, expm1, log,
log1p, sin, cos against libm for NaN/inf/zero-sign class: 0 differences (31 apparent
lgamma differences are Python raising `ValueError` at poles and overflow; corvus returns
+inf, which C23 Annex F gives).

NaN propagation (CONFIRMED). Every function returns NaN for NaN in any argument and
preserves the payload of the last NaN argument, as `corvus.h`
documents: 0 failures over 4 + 4 + 128 + 469 NaN-bearing tuple groups per function.
[CORRECTED] A signalling NaN is returned unchanged, not quieted: this report's own
`neon-edge.tsv` returns the input `7ff0000000000001` bit for bit, as on x86. And `lbeta`
does not preserve payloads: every NaN in its two-argument pool was the canonical
`7ff8000000000000`, which is also the fresh quiet NaN `lbeta` returns, so the probe could
not tell the two apart. Payload-carrying NaNs on Z get the fresh quiet NaN, as `corvus.h`
documents.

Not covered: sites whose operand can be NaN or ±inf only through an intermediate that no
public input of the corpus produces. The random pool mixes uniform bit patterns,
log-uniform magnitudes, (0,1), small integers and specials, which is wide but not
exhaustive.

### 3.2 Item 2: FP contraction (AppleClang arm64)

`compile_commands.json` (83 entries, Release, `-O3 -arch arm64`):

- 76 entries carry `-fno-fast-math -ffp-contract=off`: all 19 library TUs (`src/`), and
  57 of 58 `tests/` entries (tests, benches, `hunt_probe`, dd-core tests).
- 7 without it, all intentional or consumer-style: `tests/fp_guard_probe.cpp` as the
  `fp_guard_tripwire` target (`-ffast-math` on purpose, `EXCLUDE_FROM_ALL`; its twin
  `fp_guard_override` has `-ffast-math -fno-fast-math -ffp-contract=off`), and the 6
  `examples/*.cpp` (public API consumers). `examples/von_mises_density` compiles to 3
  scalar `fmadd` and `students_t` to 3 vector `fmla` in the consumers' own arithmetic;
  that is the "consumer compiles with its own flags" case, harmless to corvus.
- Generators and reference helpers are Python (`tools/`, `tools/hunt/`): no C++ to build.
- `include/corvus/corvus.h` has no inline FP: only `std::span` declarations and
  `constexpr int` version constants. A consumer's flags cannot change corvus arithmetic
  through the public header (CONFIRMED).

IR evidence (CONFIRMED; commands in section 6). For each of the 19 `src/*.cpp`, clang with
the exact build flags and `-S -emit-llvm`: `llvm.fmuladd` 0, `contract` flags on
`fmul`/`fadd`/`fsub` 0, fast-math flags 0, in every TU.

Object evidence (CONFIRMED). `llvm-objdump -d` of every `libcorvus` object:

| TU | IR `llvm.fma` calls | object FMLA+FMLS | scalar FMADD/FMSUB/FNMADD/FNMSUB |
|---|---|---|---|
| bessel | 96 | 96 | 0 |
| beta | 3480 | 3480 | 0 |
| betainv | 4400 | 4400 | 0 |
| digamma | 196 | 196 | 0 |
| erf | 130 | 130 | 0 |
| erfc | 228 | 228 | 0 |
| erfinv | 522 | 522 | 0 |
| exp | 296 | 296 | 0 |
| gamma | 1404 | 1404 | 0 |
| gammainv | 2240 | 2240 | 0 |
| lgamma | 354 | 354 | 0 |
| log | 276 | 276 | 0 |
| trig | 476 | 476 | 0 |
| trigamma | 218 | 218 | 0 |
| `*_data.cpp`, `target.cpp` | 0 | 0 | 0 |

Every fused multiply-add in the library comes from an explicit `llvm.fma` (`ops::MulAdd`,
`MulSub`, `NegMulAdd`, `ProdLow`'s fused residual) one for one; the compiler fused nothing.
Test and bench objects that include kernel headers show FMLA counts from the same intrinsic
path (`test_exp_dd` 32, `test_log_dd` 56, `test_dd_special` 236, the two component benches).

Library targets: the objects hold the `N_NEON` and `N_NEON_BF16` slices; counts above are
over both (the BF16 slice is not run on this M1). I did not separate them.

### 3.3 Item 3: two-lane tails

Code (CONFIRMED, `llvm-objdump -d` of `N_NEON::ErfImpl`, 0xa88-0x141c):

- `cmp x2,#1; b.ne ...` then `ld1r.2d {v21},[x20]` (broadcast load) ... `str d0,[x0]`:
  a span of one is a broadcast, one kernel run, lane 0 stored; no masked load.
- Tail store: `cmp x21,#1; b.ne; str d0,[x0]`. For `m > 1` the object calls `memcpy` from a
  stack buffer (`stur q0` + `bl`), a branch that cannot execute when `N = 2` (a remainder
  after 2-lane vectors is 0 or 1).
- No `hn::LoadN`/`StoreN`/masked store instruction anywhere (section 2, F3.2). Blends use
  `bif`/`bit`/`bsl` on full registers only.
- `DriveUnary` runs two vectors per iteration on 2-lane targets (`driver-inl.h`), then one
  vector, then the single-element tail. The bit-equality probes therefore exercise: the
  2-vector loop, the 1-vector loop, the broadcast tail, and the span of one.

Probes (CONFIRMED, 0 mismatches). `probe_edge`: for every tuple, the span-of-one result
against (a) sizes 2-5 with the element at every position and 12 hostile fillers (NaN, ±inf,
±0, DBL_MAX, denormal-min, -1e300 ...), (b) in place at sizes 1-5, aliasing each input
argument in turn, every position, (c) a 1,001-element span at 5 phases, out of place and in
place. 1,888,260 comparisons. `probe_rand`: 100,001 random tuples per function (odd length):
span of one vs one long span, chunks of 1,2,3,4,5 repeating (out of place and in place on
every argument), and sizes 1-9 at offsets 0-2; 27 functions, 0 mismatches. `probe_scalar`:
the 8 scalar overloads against span-of-one, 1,320,000 comparisons, 0 mismatches.

### 3.4 Item 4: concurrent first calls

State (CONFIRMED by grep): corvus has no `thread_local`, `std::call_once`, mutex or atomic
outside `route_census.cpp` (census builds only). Dispatch tables are `HWY_EXPORT`
constant arrays. The one mutable state is Highway's `ChosenTarget::mask_`
(`targets.h:379`, `std::atomic<int64_t>`, seq_cst, initial 1). A first call runs
`Update(SupportedTargets())`, a store of the same value from every racing thread.
`SupportedTargets()` lives in `libhwy.dylib` (F3.4).

Stress (`audit-neon/stress_first_call.cpp`, CONFIRMED). Golden outputs for all 27 functions
are computed single threaded. Each round calls `hwy::GetChosenTarget().DeInit()` (checked:
`IsInitialized()` is false afterwards and true after the join), parks T threads on a start
flag, releases them together, and each thread makes its first corvus calls across 3-7
functions chosen so that different threads hit each family first in different rounds; some
threads open with `active_target()`. Every result is compared bitwise to the golden output.

| Build | Fresh processes | Threads | Rounds each | Result |
|---|---|---|---|---|
| TSan (`-fsanitize=thread`, `libcorvus` instrumented) | 100 | 8 | 3 | 0 reports, 0 mismatches |
| TSan | 500 | 16 | 4 | 0 reports, 0 mismatches |
| TSan | 300 | 4 | 6 | 0 reports, 0 mismatches |
| plain Release (real weak-memory hardware) | 1,500 | 8 | 5 | 0 mismatches |
| plain Release | 1,000 | 32 | 5 | 0 mismatches |

Positive control: the same TSan toolchain reports a deliberate data race in a 4-line program
(`racectl.cpp`). TSan does not model memory-order effects; the plain runs on the real core
cover that, and found nothing. A deadlock or hang would have shown as a stuck process; none.

Reentrancy from another library's pool worker: not tested (no libstats pool here). Corvus
holds no locks and no per-call global state, so nesting is safe by construction (INFERRED).

## 4. What was checked and found clean

- 27 public functions x edge pools x {span of one, lane positions 0..4 in sizes 2-5 with
  hostile fillers, in place on each argument, 1,001-element long span out of place and in
  place}: bit-identical.
- 27 functions x 100,001 random tuples: long, chunked 1-5, in place, sizes 1-9: bit-identical.
- 8 scalar overloads vs span-of-one: bit-identical.
- Documented specials: 13,282 checks, 0 violations. NaN propagation with payload: 0 failures.
- NEON native, NEON+ASan/UBSan, x86-semantics emulation, NaN-propagating Min/Max: bit-identical.
- No out-of-bounds gather (ASan, native and x86-emulated indices).
- `ctest` 41/41 at `CORVUS_EXPECT_TARGET=NEON`; Release build has 0 warnings.
- Zero `fmuladd`/`contract` in IR; FMLA count = explicit `llvm.fma` count; no scalar fused op.
- Build flags: all library and test TUs carry `-ffp-contract=off`.

## 5. What was not checked

- Part 1's full NEON edge sweep against an mpmath oracle (ULP, region and seam edges by
  one ulp, subnormal outputs). This report compares NEON to itself, to documented
  specials and to libm class only; accuracy stays as `ACCURACY.md` states.
- The `N_NEON_BF16` slice was compiled but not run (no BF16 core here).
- Each of the 133 `Min`/`Max` sites individually; classification is by pattern plus the
  three-semantics differential (F3.3). A site that matters only for an input pattern the
  corpus never forms would be missed.
- AVX-512 and AVX10.2 conversion semantics: read, not run (table in F1).
- A seeded-defect control for the tail probe and for the Min/Max axis, and a regression
  guard that fails first. The ConvertToInt/gather axis has a positive control (ASan).
- `SupportedTargets()` inside `libhwy.dylib` under TSan; reentrancy from a thread pool;
  GCC or other compilers on arm64; Linux arm64; weak-memory behaviour on other cores.
- Any timing, any placement effect (brief items 1, 3, 4, 7).

## 6. Reproduce

Probe sources, scripts, logs, the `ops-inl.h` patches and `out/neon-edge.tsv` are under
`audit-neon/`. Binaries and the 21 MB random dumps are not committed; every variant's dump
was byte-identical to `neon-rand.bin`, and every edge dump to `neon-edge.tsv`.

```sh
cmake -B build-neon-audit -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build-neon-audit
CORVUS_EXPECT_TARGET=NEON ctest --test-dir build-neon-audit
audit-neon/build.sh build-neon-audit audit-neon/probe_edge.cpp audit-neon/out/probe_edge
audit-neon/out/probe_edge --dump audit-neon/out/neon-edge.tsv     # span-of-one bits, for later diff vs Z
python3 -I audit-neon/speccheck.py audit-neon/out/neon-edge.tsv
audit-neon/build.sh build-neon-audit audit-neon/probe_rand.cpp audit-neon/out/probe_rand
audit-neon/out/probe_rand --n 100001 --dump audit-neon/out/neon-rand.bin
# TSan stress
cmake -B build-neon-tsan -G Ninja -DCMAKE_BUILD_TYPE=Release -DCORVUS_BUILD_TESTS=OFF -DCORVUS_SANITIZE=thread
cmake --build build-neon-tsan
audit-neon/build.sh build-neon-tsan audit-neon/stress_first_call.cpp audit-neon/out/stress_tsan -fsanitize=thread -g
audit-neon/stress_first_call.sh audit-neon/out/stress_tsan 500 16 4
# contraction: objects and IR
for o in build-neon-audit/CMakeFiles/corvus.dir/src/*.o; do llvm-objdump -d --no-show-raw-insn $o | awk '{m=$2; sub(/\..*/,"",m); if (m~/^(fmadd|fmsub|fnmadd|fnmsub)$/) s++; if (m~/^(fmla|fmls)$/) v++} END{print s+0, v+0}'; done
```

The x86-emulation tree: copy the repo and apply `audit-neon/ops-inl-x86emu.patch` (in
`src/ops-inl.h` it replaces `Min` with
`IfThenElse(Lt(a,b), a, b)`, `Max` with `IfThenElse(Gt(a,b), a, b)`, and `ConvertToInt` with
a scalar loop (NaN or `< -2^63` -> `INT64_MIN`, `>= 2^63` -> `INT64_MAX`)); build with
`-DCORVUS_SANITIZE="address;undefined"`.

`probe_edge` and `probe_rand` emit one line per tuple with the span-of-one result bits, so
Z's harness output can be diffed against `audit-neon/out/neon-edge.tsv` once both use the
same pools (the pool is `basePool()` in `probe_edge.cpp`). Note `probe_rand`'s UBSan notes
("non-zero offset 8 to null pointer") are in the probe, from unused argument columns, not
in corvus.

## 7. Fix checklist

1. [docs, DONE on `main`, `61bae0b`] `docs/NUMERICAL-DOCTRINE.md:136-137`: replace "ARM
   fmin propagates it" with the FMINNM semantics and the full divergence table of F1. Keep
   the scrub-before-gather rule.
2. [docs, DONE in #130] `docs/NUMERICAL-DOCTRINE.md` or ENVIRONMENT.md: note that on
   AppleClang/NEON `-ffp-contract=off` is a no-op for kernels, so a contraction A/B there
   proves nothing (F2), and the real contraction check is the IR/object count equality of
   section 3.2.
3. [DROPPED, CORRECTED] ~~`lbeta` doc says NaN payload is not preserved; it is.~~ The doc
   is right; see the correction in section 3.1.
4. [test, filed as #136, v1.5.0] A guard for the Min/Max axis with a seeded defect, if the
   project wants one: build the x86-emulation `ops-inl.h` as a CI leg on any tier and
   `cmp` the edge dump.
5. [handover to Z, DONE] Diff Z's span-of-one dump against `audit-neon/out/neon-edge.tsv`
   for bitwise identity of the scrub-sensitive families: AVX3_ZEN4 and AVX2 are identical;
   SSE4, SSSE3 and SSE2 differ on 4 lines, `cos` and `sin` by 1 ulp
   (`docs/PLACEMENT-SIMD-THREADING-AUDIT.md` §3.5).

No changes to library, build or bench files are proposed. Nothing in `ACCURACY.md` or
`PERFORMANCE.md` is invalidated by this audit.
