# Accuracy Audit

corvus claims accuracy only where it has been measured on real silicon. This
document gives, for each function, the bound, its exceptions, the method, and
how the bound was measured. A change to a kernel or a test gate updates it in
the same change set. `docs/bench-evidence/ACCURACY-HISTORY.md`, in the repository
but not in release tarballs, records how past defects were found and fixed.

Every function section has the same order: bounds, exceptions and caveats,
special values, advice on use, method, evidence, errata. To use a function, read
as far as the advice. The rest is for a numerical reader.

**Terms**

- **ULP**: the distance between two results, counted in representable doubles.
- **Real error**: |result − exact|, in ulps and not rounded to an integer. A
  result can be 1 ULP from the right one with a real error just above 0.5.
- **Correctly rounded (CR)**: the result is the double nearest the exact value.
  **not-CR** is the fraction of results that are not.
- **Near-tie**: a case whose exact value lies almost midway between two doubles,
  so that a very small error selects the wrong one.
- **FMA**: fused multiply-add. NEON, AVX2 and the AVX-512 tiers have it; SSE4,
  SSSE3 and SSE2 do not.
- **dd**: double-double, a value held as the unevaluated sum of two doubles.
- **Ridge**: the region where an incomplete gamma or beta function changes from
  0 to 1, near x = a for gamma and near the mean x = a/(a+b) for beta.
- **Direct side, complement**: of two functions that sum to 1, the kernel
  computes one directly and returns 1 minus it for the other.

## Bounds at a glance

These bounds hold on every validated tier. "Correctly rounded" is measured: it
is true of every reference row, except where the function's section names a
near-tie. A bound stated for a whole function is that of its loosest region; the
sections give the rest.

| Function | Bound | Where it differs |
|---|---|---|
| `erf` | <!-- claim: erf --> 1 ULP | |
| `erfc` | <!-- claim: erfc.tail --> 2 ULP | <!-- claim: erfc.core erfc.subnormal --> 1 ULP for x ≤ 6 and for subnormal results |
| `erfinv`, `erfcinv` | <!-- claim: erfinv --> 1 ULP | |
| `lgamma` | <!-- claim: lgamma.pos lgamma.neg --> 1 ULP | near its zeros on the negative axis, <!-- claim: lgamma.neg_abs --> 2^−53 absolute |
| `lbeta` | <!-- claim: lbeta.relative --> 1 ULP | where the magnitude of the result is below 1, <!-- claim: lbeta.abs --> 2^−53 absolute |
| `digamma` | <!-- claim: digamma --> 1 ULP | near its zeros on the negative axis, <!-- claim: digamma.neg_abs --> 2^−53 absolute |
| `trigamma` | <!-- claim: trigamma --> 1 ULP | |
| `gamma_p`, `gamma_q` | <!-- claim: gamma.R3.dir --> 2 ULP | <!-- claim: gamma.R1 gamma.R2 gamma.R4 --> 1 ULP away from the ridge x ≈ a |
| `beta_p`, `beta_q` | <!-- claim: beta.R3.dir --> 3 ULP | <!-- claim: beta.R1 beta.R2.dir beta.R4.dir --> 1 ULP away from the ridge |
| `gamma_p_inv`, `gamma_q_inv` | <!-- claim: gammainv --> 1 ULP | |
| `beta_p_inv`, `beta_q_inv` | <!-- claim: betainv --> 1 ULP | <!-- claim: betainv.B --> 2 ULP for huge shapes; a backward error where the quantile is ill-conditioned |
| `i0`, `i1`, `i0e`, `i1e` | <!-- claim: bessel --> 1 ULP | |
| `cos`, `sin` | <!-- claim: trig --> 1 ULP | |
| `exp` | <!-- claim: exp.normal --> correctly rounded | <!-- claim: exp.subnormal --> 1 ULP for subnormal results |
| `log`, `log1p` | <!-- claim: log --> correctly rounded | |
| `expm1` | <!-- claim: expm1 --> correctly rounded | |
| `log1pmx` | <!-- claim: log1pmx --> correctly rounded | |

## Methodology

**Oracle.** mpmath computes the reference values at 50–60 decimal digits
(`tools/gen_*_reference.py`). Each is rounded once, ties to even, to the nearest
double, or to a dd pair where the kernel under test carries more than working
precision. The points deliberately include the worst cases for each method:
region boundaries at the bit level, ranges prone to cancellation, and subnormal
results.

**Metric.** ULP distance uses the ordered-bits mapping (sign-magnitude to
monotonic integer), so adjacent doubles differ by 1 everywhere, including across
±0 and into the subnormals.

**Real error.** An integer bound B fails only once the real error passes B + ½,
which a finite reference set seldom reaches. The maximum real error shows a loss
of accuracy sooner. Each gate region therefore also enforces two ceilings on it,
separately for tiers with and without FMA:

- the contract ceiling, B + ¼ (½ for a correctly rounded cell);
- a regression pin, the measured maximum + 0.02 (`tests/data/real_pins.txt`). A
  pin above its contract ceiling names the issue that tracks the defect.

The internal dd files and the backward intervals of the beta inverses are
exempt, because their gates already measure a continuous error.

**Strata appendix.** Beyond its generator's own points, every public reference
file has an appendix: the bit-neighborhood of each kernel seam and a
full-mantissa band on each side, subnormal inputs and outputs, dense fills,
near-tie rows and extreme cross-products. Two oracle forms, or one form at two
precisions, certify every appended row, and `tests/data/ref_counts.txt` fixes
the row counts. Rows on which a kernel breaks its published bound are counted,
but not gated until the fix lands.

**Gates.** The `test_*_ulp` programs fail on any result past an enforced bound, and
CI runs them. `tests/data/bounds.txt` holds the enforced and the
published bound of every gated region, and the `claims_check` test compares the
marked bounds in this file, README.md, USER-GUIDE.md and corvus.h with it.

**Tiers.** corvus claims a bound only for tiers validated on native hardware.
Capping a build with `CORVUS_DISABLED_TARGETS` counts as native for any tier at
or below the best one the host CPU has.

**Floating-point contraction is disabled** (`-ffp-contract=off`). The dd
arithmetic is exact only if each IEEE operation is rounded as written, and every
fusion the kernels want is an explicit `ops::MulAdd`. Consumers do not inherit
the flag: it is PRIVATE to corvus's own translation units.

**Names used in the Method sections.** Sterbenz's lemma says that the difference
of two doubles close to each other is exact. TwoSum returns a sum together with
its exact rounding error.

**Benchmarks** are not accuracy claims. They are in docs/PERFORMANCE.md.

## What the evidence does and does not cover

**A bound is a measured maximum, not a proof.** It is the worst error over a
reference set chosen to include the method's worst cases. Denser sampling has
since found a worse row for several published bounds; the Errata subsections say
which. The known gaps are:

- **Incomplete beta inverses at extreme shapes.** The oracle could not certify
  115 inverse-beta edge rows (54 on one side, 61 on the other) in the time or
  memory allowed. It also cannot reach roots off the median once a shape passes
  about 10^100, or pairs that are both extremely small. The evidence there is
  indirect: the forward function brackets the returned x.
- **`gamma_p` and `gamma_q` for a above 10^8** near the ridge rest on one
  asymptotic oracle. It was certified independently at 81 points up to 10^8 and
  agreed to 9·10^−36.
- **Four rarely taken branches** in the inverse kernels are neither reached by
  any test input nor proven unreachable. Each has a `ROUTE-OPEN` comment.
- **NEON's edge cases** are compared bit for bit with `AVX3_ZEN4`, which was
  scored against the oracle. The oracle was not run on NEON for them.
- **`AVX3_SPR`, `AVX10_2` and default MSVC builds**: see the validation matrix.

## Floating-point environment

The bounds hold in the default environment: rounding to nearest, exceptions
masked. Outside it, measured on Zen 4 over seven tiers and 4,099 inputs per
function:

- **Flush-to-zero and denormals-are-zero.** Results do not change, since v1.3.0:
  each call turns the modes off for its own duration, on x86 and on AArch64 with
  GCC or Clang. The `fp_env` test holds this over 21,816 rows. Before v1.3.0
  some tiny or extreme arguments gave wrong results in that mode.
- **Directed rounding.** No bound is claimed. Every function but `cos` and `sin`
  stayed within 2 ULP of its round-to-nearest result on every tier. `cos` and
  `sin` stayed within 1 on SSE4 and above, but on SSSE3 and SSE2 they are wrong,
  by up to 1.8·10^9 ULP for |x| ≤ 100. That defect is open as #135.
- **Status flags** are unspecified. A valid input can raise invalid or
  underflow, because unused lanes still run a region's arithmetic, so do not
  call corvus with traps unmasked.

## Do results differ between machines?

Not within a tier, and between tiers only in the last bit or two.

- **One value gives one result**, whatever the array length, its position in the
  array, in-place use, or the scalar form. This holds over 87,927 edge rows on
  every tier.
- **Every tier with FMA gives the same bits**: NEON, AVX2 and the AVX-512 tiers,
  across every compiler and OS tested.
- **SSE4, SSSE3 and SSE2 give the same bits as each other**, and differ from the
  first group on a few values. Of 200,000 random inputs per function:

  | inputs that differ | functions |
  |---|---|
  | none | `exp`, `expm1`, `log`, `log1p`, `log1pmx`, `beta_p`, `beta_q` and their inverses |
  | under 0.01% | the Bessel functions, `lbeta`, `lgamma` |
  | 0.01 to 0.06% | `digamma`, `erfinv`, `erfcinv`, `erf`, `erfc`, the `gamma_p` and `gamma_q` inverses |
  | 0.1 to 0.5% | `gamma_p`, `gamma_q`, `trigamma`, `cos`, `sin` |

  The difference is 1 ULP, and at most 2 for `lbeta`, always within the bounds.

To get one group's results everywhere, limit the tier at run time:
`corvus::limit_target("SSE4")` returns the bits of a build capped to SSE4
(checked on all seven x86 tiers over the same 87,927 rows).

## Validation matrix

Every public function, and the two internal cores `exp_dd` and `log_dd`, passes
its gate on every tier marked here. The gates fail on any bound above the
published one. "Identical on every validated leg" below means that the largest
error in each region is the same on every row of this table. Which individual
rows are correctly rounded can differ between tiers with and without FMA, so
not-CR rates differ slightly.

| Machine, compiler | AVX-512 | AVX2 | SSE4 | SSSE3 | SSE2 | NEON |
|---|---|---|---|---|---|---|
| Zen 4 (Ryzen 7 7445HS), Windows, clang-cl 23.1.7 | ✅ native | ✅ | ✅ | ✅ | ✅ | |
| Kaby Lake (i7-7820HQ), macOS 13, AppleClang 15 | | ✅ native | ✅ | ✅ | ✅ | |
| Coffee Lake (i9-9880H), macOS 26, AppleClang 21 | | ✅ native | ✅ | ✅ | ✅ | |
| Ivy Bridge (i7-3820QM), Linux, clang 18 and GCC 13.3 | | | ✅ native | ✅ | ✅ | |
| Apple M1, macOS 27, AppleClang 21 | | | | | | ✅ native |

- **When.** v1.3.0, 2026-12-21 to 23, 44 of 44 tests on each tier with the tier
  asserted and no compiler warning. No kernel's arithmetic has changed since
  v1.2.0, and every error report equals v1.2.1's line for line. Evidence:
  `docs/bench-evidence/2026-12-2*-v1.3.0/`.
- **Tiers below native** are builds capped with `CORVUS_DISABLED_TARGETS`, run
  on the same silicon.
- **AVX-512** is `AVX3_ZEN4`, with `AVX3_DL` and `AVX3` by capping. No hosted CI
  runner has it, so it is run by hand on the Zen 4 machine.
- **`AVX3_SPR` and `AVX10_2`** have no validation claim: no machine here runs
  them. Under Intel SDE, an emulator, both gave reports and edge-case bits
  identical to `AVX3_ZEN4`.
- **NEON** covers `NEON_BF16` (M2 and later), which adds no double-precision
  instruction. CI once ran it natively and its report matched NEON's exactly.
- **CI** repeats the Linux/GCC sweep of the x86 tiers and the NEON run on every
  push that changes code.
- **Windows figures come from clang-cl only.** mingw GCC miscompiles 256-bit
  vector arguments (GCC PR 126741) and faults, so it is valid here only for the
  128-bit tiers. A default MSVC build stops at AVX2, so no AVX-512 claim can
  come from one.

## erf

### Bounds

| Region | Bound | Correctly rounded |
|---|---|---|
| all x | <!-- claim: erf --> 1 ULP | 99.86% of rows on AVX3_ZEN4, 99.81% on SSE4 and SSE2 |

### Special values

erf(±0) = ±0 and erf(±inf) = ±1. NaN propagates with its payload. For
|x| ≥ 5.9215871957945071, the smallest double whose erf rounds to 1, the result
is ±1, which is correctly rounded.

### Method

A 1537-entry table on the grid r = j/256 over [0, 6] holds erf(r) as a
compensated pair and its derivative. A local Taylor series to d⁶ in the exact
residual d = |x| − r corrects it. For |x| ≤ 1/512 the kernel uses the Maclaurin
series with 2/√π as a dd, which rounds once.

### Evidence

The reference has 19,439 rows. Of these, 3,001 are subnormal, and all pass at 1
ULP. For |x| ≤ 1/512, all 15,758 points tried are correctly rounded. The largest
real error is 0.86 ulp with FMA and 1.10 without; the 1.10 lies in the table
cell next to |x| = 1/512.

## erfc

### Bounds

| Region | Bound | Note |
|---|---|---|
| \|x\| ≤ 6 | <!-- claim: erfc.core --> 1 ULP | |
| x > 6, normal result | <!-- claim: erfc.tail --> 2 ULP | measures ≤ 0.53 real; 2 ULP stands as the contract floor |
| x > 6, subnormal result | <!-- claim: erfc.subnormal --> 1 ULP | x in (26.5433, 27.22602) |

The measured errors are identical on every validated tier. For x < −6 the result
is exactly 2, which is correctly rounded.

### Special values

erfc(±0) = 1, erfc(−inf) = 2 and erfc(+inf) = 0. erfc(x) = 0 from x = 27.22602
on. NaN propagates with its payload.

### Method

**Core, |x| ≤ 6.** The kernel forms 1 ∓ erf(|x|) from the erf table, keeping the
exact residual, so the cancellation in 1 − erf loses no low bits. The Taylor
series runs to d⁸, because erfc needs the correction to be accurate relative to
erfc.

**Tail, x > 6.** erfc(a) = e^(−a²) · G(1/a) / a, with G in dd to 2^−64. a² is
split exactly before the exponential, because an error of ½ ULP in a² alone
would cost ~360 ULP at a = 27. Everything after the exponential stays in dd. The
kernel rounds once, and that rounding includes the power-of-two scaling, so a
subnormal result is rounded once too.

### Evidence

Sweeps of 40,000 points over the normal and the subnormal tail read a maximum
real error of 0.500, the same on AVX3_ZEN4, SSE4 and SSE2. The gates pin 0.53
for the normal tail and 0.52 for the subnormal one.

## lgamma

### Bounds

| Region | Bound | not-CR |
|---|---|---|
| 0 < x < ½ | <!-- claim: lgamma.pos --> 1 ULP | 0.04% |
| ½ ≤ x ≤ 5/2, both zeros | <!-- claim: lgamma.pos --> 1 ULP | 0.78% |
| 5/2 < x < 8 | <!-- claim: lgamma.table --> 0 ULP: correctly rounded except within ~2^−12 ulp of a tie | 1 near-tie |
| x ≥ 8 | <!-- claim: lgamma.stirling --> 0 ULP: correctly rounded except within ~2^−15 ulp of a tie | 1 near-tie |
| x < 0, \|lgamma\| ≥ 1 | <!-- claim: lgamma.neg --> 1 ULP | 0.03% |
| x < 0, \|lgamma\| < 1 | <!-- claim: lgamma.neg_abs --> 2^−53 **absolute** | 1.25% |

Identical on every validated tier.

### Exceptions and caveats

**The absolute band on the negative axis.** The last row is an absolute bound
because a relative one is impossible there. For x < 0, lgamma vanishes wherever
|Γ(x)| = 1: twice in every interval (−n−1, −n) for n ≥ 2. None of these zeros is
a representable double and none has a closed form, so near them a fixed absolute
error is an unbounded relative one.

On the positive axis the only zeros are x = 1 and x = 2. The kernel reproduces
both exactly, and relative accuracy holds arbitrarily close to them.

**Known near-ties.** Two reference rows in the correctly rounded regions miss:
lgamma(0x1.a1f3dc0403336p+1), 3.7·10^−5 ulp from a midpoint, and
lgamma(0x1.9bdb8fed86e38p+3), 1.8·10^−5 ulp from one. In 5/2 < x < 8, 19 of
6·10^6 random inputs also missed, all within 3.7·10^−5 ulp of a midpoint and
identically on AVX3_ZEN4, SSE4 and SSE2.

### Special values

lgamma(1) = lgamma(2) = +0. The result is +inf at every pole, at both
infinities, and on overflow above 0x1.754d9278b51a7p+1014 ≈ 2.5599833e305. NaN
propagates with its payload.

### Method

Every region accumulates in dd and rounds once.

- **0 < x ≤ 5/2**: polynomial fits of lgamma(c + t)/t around the zeros c = 1 and
  c = 2. t = x − c is exact by Sterbenz, so t·B(t) reproduces each zero. Below ½
  the kernel evaluates lgamma(1 + x) − log x.
- **5/2 < x < 8**: a table of degree-8 Taylor expansions, good to 2^−65.0
  relative. That is at most 2^−12 ulp and sets the near-tie window.
- **x ≥ 8**: Stirling's formula, with its remainder fitted in 1/x².
- **x < 0**: reflection in the form Γ(1−x) = −x·Γ(−x), whose argument −x is
  exact where 1 − x is not.

### Evidence

The reference has 19,255 base rows, 24,802 with the strata appendix. It contains
the negative-axis zero crossings, bisected to the bit, and gates the bands above
and below |lgamma| = 1 separately, so averaging hides neither. In 5/2 < x < 8,
all 24,880 points of a separate search are correctly rounded on AVX3_ZEN4, SSE4
and SSE2.

## erfinv and erfcinv

### Bounds

| Region | Bound | Note |
|---|---|---|
| the whole domain of both | <!-- claim: erfinv --> 1 ULP | down to the smallest subnormal `erfcinv` result, and next to `erfcinv`'s zero at z = 1 |

Measured on all five validated x86 tiers and NEON. NEON matches the x86 FMA
tiers point for point: the same not-CR counts and the same worst inputs.

### Special values

- `erfinv(±0) = ±0`, `erfinv(±1) = ±inf`, `|y| > 1 → NaN`
- `erfcinv(1) = +0`, `erfcinv(0) = +inf`, `erfcinv(2) = -inf`, `z` outside
  `[0, 2] → NaN`
- NaN propagates with its payload in both.

### Method

Both functions use two cores. Every argument passed to a core is exact by
Sterbenz:

```
erfinv(y):  |y| <= 1/2       -> C(y)
            1/2 < |y| < 1    -> sign(y)*T(1 - |y|)
erfcinv(z): z in [1/2, 3/2]  -> C(1 - z)
            z < 1/2          -> T(z)
            z > 3/2          -> -T(2 - z)
```

- **C** (|x| ≤ ~0.4769) is one polynomial fit, x = y·Pc(y²), of degree 16 in y²
  with three dd leading coefficients. The condition number of erfinv is ≈1.0–1.2
  there, so refining against erf would only pass on erf's ~1-ULP error.
- **T(s)** solves erfc(x) = s for the positive root. A polynomial seed, accurate
  to 2^-19 relative, is refined by one dd Halley step against erfc's own
  unrounded core for x < 6, and in log space for x ≥ 6, where it stays well
  scaled for subnormal s. The final sum is the one unavoidable rounding.
  `erfinv` never passes x ≈ 5.86, so only `erfcinv` uses the far tail.

### Evidence

The oracle for `erfinv` is mpmath's `erfinv`, which is accurate over its whole
domain. For `erfcinv` it is root-finding on log(erfc(x)) − log(s) for s < ½, and
mpmath's `erfinv(1 - s)` for s ≥ ½, where forming `1 - s` loses no precision.

## gamma_p and gamma_q

### Bounds

| Region | gamma_p | gamma_q |
|---|---|---|
| R1, power series for P | <!-- claim: gamma.R1 --> 1 ULP, direct (0.02% not-CR) | <!-- claim: gamma.R1 --> 1 ULP, complement (0.10%) |
| R2, continued fraction for Q | <!-- claim: gamma.R2 --> 1 ULP, complement (~0.4% near x = a+1) | <!-- claim: gamma.R2 --> 1 ULP, direct (0.04%) |
| R3, Temme expansion on the ridge, direct | <!-- claim: gamma.R3.dir --> 2 ULP (1 measured) | <!-- claim: gamma.R3.dir --> 2 ULP (1 measured) |
| R3, complement | <!-- claim: gamma.R3.cmp --> 1 ULP | <!-- claim: gamma.R3.cmp --> 1 ULP |
| R4, small a, Q direct | <!-- claim: gamma.R4 --> 1 ULP, complement (0.03%; erratum) | <!-- claim: gamma.R4 --> 1 ULP, direct (1.4%) |

Identical on every validated leg. All these bounds are relative.

### Exceptions and caveats

- **P + Q = 1 is not a separate bound.** Each output carries its own ULP bound,
  so the sum could in principle miss 1 by more than 1 ULP. Measured exactly from
  the returned doubles over dense sweeps of R1–R4 on AVX3_ZEN4,
  |P + Q − 1| ≤ 0.5 ulp(max(P, Q)).
- **Tails.** Results underflow gradually. Results below e^−800 saturate to
  exactly 0, and their complements to 1.
- **A probability is never negative**, signed zero included: a clamp returns +0
  where rounding in R4 would leave a negative residue.

### Special values

These follow SciPy's limits. NaN payloads are preserved.

- x < 0, a < 0, (0, 0) and (∞, ∞) give NaN.
- x = 0 with a > 0 gives P = +0, Q = 1; a = 0 with x > 0 gives P = 1, Q = +0.
- x = +∞ gives P = 1, and a = +∞ gives Q = 1.

### Method

The kernel computes one side directly and forms the other as 1 ⊖ dd, taking the
smaller side directly except in part of R1, where the complement can be as small
as ~0.13. Subtracting before any rounding keeps the relative bound there too. Every assembly is in dd
with one rounding. R1 is a power series for P. R2 is Legendre's continued
fraction for Q, evaluated backward because the forward form can converge
falsely. R3 is Temme's uniform asymptotic expansion, from a = 20 up. R4 is an
expansion of Γ(a,x) that keeps Q accurate in relative terms down to a = 1e-300.
The region map and the error budget are in src/gamma-inl.h.

### Evidence

The reference has 21,369 base rows. With the strata appendix it has 27,019 rows
for gamma_p and 27,009 for gamma_q.

### Errata

**Erratum (R4 complement, v1.1.0).** Through v1.0.x the gamma_p R4 complement
was documented as correctly rounded (0 ULP). The bound is 1 ULP. No release met
the old one: a dense re-score with two independent oracles found it 1 ulp off on
0.2–0.4% of rows near the region's seams, which the reference set had not
sampled. The cause is the direct side's dd error through lgamma(1+a), not the
rounding of the complement.

## beta_p and beta_q

### Bounds

The same bounds apply to beta_p and beta_q; which of them is the direct side
depends on the point.

| Region | Direct side | Complement |
|---|---|---|
| R1, power series | <!-- claim: beta.R1 --> 1 ULP (0.02% not-CR) | <!-- claim: beta.R1 --> 1 ULP |
| R2, continued fraction | <!-- claim: beta.R2.dir --> 1 ULP (0.03%) | <!-- claim: beta.R2.cmp --> 1 ULP (CR except near-ties; erratum) |
| R3, Temme expansion on the ridge | <!-- claim: beta.R3.dir --> 3 ULP (1 measured; 8–10%) | <!-- claim: beta.R3.cmp --> 1 ULP |
| R4, one parameter tiny | <!-- claim: beta.R4.dir --> 1 ULP (5 of beta_q's 14,618 rows and 2 of beta_p's 2,939 not CR) | <!-- claim: beta.R4.cmp --> 0 ULP (CR) |
| R4, results near one routed from R1 | <!-- claim: beta.R4pr.dir --> 1 ULP (0 measured) | <!-- claim: beta.R4.cmp --> 0 ULP (CR) |
| Gamma limit, one parameter ≥ 2^47 | <!-- claim: beta.GL --> 1 ULP (CR except near-ties; 0.04% dense) | <!-- claim: beta.GL --> 1 ULP (CR except near-ties; 0.21% dense) |

Identical on every validated leg. The bounds are relative down to the subnormal
band.

### Exceptions and caveats

- **Largest real errors.** R3 reaches 1.15 ulp; halving the error of its S sum
  is open as #95. R4 reaches 0.61 ulp near the limits of its region.
- **P + Q = 1** holds within 1 ULP on all 43,047 base rows.
- **Tails.** Results underflow gradually. Fully saturated pairs return exactly 0
  and 1.

### Special values

- At any finite positive (a, b): x = 0 gives P = +0, Q = 1, and x = 1 gives
  P = 1, Q = +0.
- Negative or NaN inputs give NaN.
- A degenerate parameter (a or b ∈ {0, +∞}) takes its point-mass limit, except
  where it meets the x boundary that holds its own mass, which is 0·∞ and gives
  NaN. Examples are a = 0 at x = 0, b = 0 at x = 1, a = +∞ at x = 1, and both
  parameters degenerate.

### Method

The kernel uses the symmetry I_x(a,b) = 1 − I_{1−x}(b,a) to compute the small
side directly (P ≤ ½), and forms the complement as 1 ⊖ dd. R1 is a power series
in dd. R2 is a backward continued fraction, in dd where its value is large. R3
is Temme's uniform asymptotic expansion. R4 is a log-space form for one tiny
parameter, which R1 lanes whose value exceeds 1 − 2^−11 use too. The gamma-limit
row uses the incomplete-gamma limit. The region map is in src/beta-inl.h.

### Evidence

- The reference has 43,047 base rows and 251 special-value rows. With the strata
  appendix it has 51,177 rows for beta_p and 51,165 for beta_q. The stratum near
  R4's limits (`dense:r4_cap`) has 900 rows per file.
- Two gates check monotonicity in x on every target: one over all 3,278 (a, b)
  groups of the reference, with 4 ULP of slack for the kernel, and one over ten
  dense sweeps of 4,001 points, each across one region boundary. Both measure
  zero violations on every validated target.
- Every saturated pair is certified against a rigorous log-space bound.

### Errata

**Erratum (R2 complement, v1.1.0).** Through v1.0.x this cell read 0 ULP
(correctly rounded), and the gate held 0. The bound is 1 ULP. No release met the
old one: beta_p(0x1.7ebfd5597637bp+4, 0x1.390d72284b741p+4,
0x1.1e9d7495b0b32p-1) is 1 ULP off (0.5015 ulp real), a near-tie that the
reference set had never sampled. beta_q at the same point is the direct side and
is correctly rounded. The witness is now a reference row.

## digamma

### Bounds

| Region | Bound | not-CR |
|---|---|---|
| 0 < x < 1 | <!-- claim: digamma --> 1 ULP | 0.23% |
| 1 ≤ x < 2, the positive root | <!-- claim: digamma --> 1 ULP | 5.28% |
| 2 ≤ x < 8 | <!-- claim: digamma --> 1 ULP | 2.16% |
| x ≥ 8 | <!-- claim: digamma --> 1 ULP | 0.13% |
| x < 0, \|ψ\| ≥ 1 | <!-- claim: digamma --> 1 ULP | 0.27% |
| x < 0, \|ψ\| < 1 | <!-- claim: digamma.neg_abs --> 2^−53 **absolute** | 32.8% |

Identical on every validated leg. NEON matches native AVX3_ZEN4 down to the
not-CR counts; the tiers without FMA move only those counts, by a few rows.

### Exceptions and caveats

**The absolute band on the negative axis.** digamma has one zero in every
interval (−n−1, −n). None is a representable double and none has a closed form,
so no relative bound can hold near them. The largest error measured in the band
is exactly 1.00 × 2^−53.

On the positive axis the only zero is x₀ ≈ 1.46163, and relative accuracy holds
arbitrarily close to it.

### Special values

- ψ(+0) = −inf and ψ(−0) = +inf, the signed-zero convention SciPy uses. Positive
  subnormals give −inf, negative subnormals +inf.
- Every negative integer gives NaN, and so does every negative double of
  magnitude ≥ 2^53, since all of those are integers.
- ψ(+inf) = +inf and ψ(−inf) = NaN. NaN propagates.

### Method

- **0 < x < 2**: ψ = t·P(t) with t = x − x₀. The root x₀ is irrational and
  stored as a dd, so the product reproduces the zero. Below 1 the fit is shifted
  by one and 1/x is subtracted in dd.
- **2 ≤ x < 8**: the recurrence ψ(x) = ψ(x−1) − 1/(x−1), down to [1, 2).
- **x ≥ 8**: the asymptotic series with K = 9 Bernoulli terms and a dd
  logarithm.
- **x < 0**: ψ(1−x) − π·cot(πx), entirely in dd. At the double nearest each zero
  the two terms cancel by ~49 bits, so a plain-double assembly would keep only
  3–4 correct bits.

### Evidence

- The reference has 15,709 base rows, 20,356 with the strata appendix. It
  contains the doubles nearest the first twenty negative zeros, and the absolute
  band is gated separately.
- The oracle is mpmath's digamma, and every row must agree at 60 and 100 digits.
  An evaluator that shares no mpmath digamma internals re-derives 25 rows.

## trigamma

### Bounds

| Region | Bound | not-CR |
|---|---|---|
| 0 < x < 1 | <!-- claim: trigamma.pos01 --> 1 ULP (CR except near-ties; erratum) | 0.03% (1 of 2,956) |
| 1 ≤ x < 2 | <!-- claim: trigamma --> 1 ULP | 0.58% |
| 2 ≤ x < 8 | <!-- claim: trigamma --> 1 ULP | 2.97% |
| x ≥ 8 | <!-- claim: trigamma --> 1 ULP | 0.69% |
| x < 0 | <!-- claim: trigamma --> 1 ULP | 0.22% |

Identical on every validated leg. NEON matches native AVX3_ZEN4 including the
not-CR counts; the tiers without FMA move only those counts.

There is no absolute-error band. ψ₁(x) = Σ 1/(x+n)² is a sum of squares,
positive wherever it is finite, so unlike lgamma and digamma it has no zero on
either axis.

### Special values

These differ from digamma's on purpose, because every pole of ψ₁ is a double
pole with an unambiguous sign.

- +inf at ±0, at every negative integer, at every negative double of
  magnitude ≥ 2^53 (all of which are integers), and at subnormals of both signs.
- ψ₁(+inf) = +0, and ψ₁(−inf) = +inf as in SciPy. NaN propagates.

### Method

- **0 < x < 2**: a Chebyshev fit of degree 27. Below 1 the fit is shifted by one
  and 1/x² is added in dd.
- **2 ≤ x < 8**: the recurrence down to [1, 2). It amplifies the fit's error by
  up to 12.4×. The bound holds, but the not-CR rate is higher here: 2.97% with
  FMA, 4.44% without.
- **x ≥ 8**: the asymptotic series with K = 11 Bernoulli terms.
- **x < 0**: ψ₁(x) = π²/sin²(πx) − ψ₁(1−x), in dd. The two terms cancel by at
  most 0.15 bit, against ~49 bits in digamma's reflection.

### Evidence

The reference has 14,928 base rows, 18,837 with the strata appendix. The oracle
is mpmath's polygamma(1, ·), and every row must agree at more than one
precision. Far-negative rows go through the reflection, because mpmath's own
negative-axis code is too slow there. A direct sum with Euler–Maclaurin
re-derives 25 rows independently.

### Errata

**Erratum ((0, 1), v1.1.0).** Through v1.0.x this cell read correctly rounded (0
ULP), while its gate was always 1 ULP. The bound is 1 ULP. No release met the
old one: trigamma(0x1.f24f9e4bebb8fp-1) is 1 ULP off on AVX3_ZEN4, a near-tie
with residual r = 0.4978, and correctly rounded on SSE4 and SSE2. The witness is
now a reference row.

## gamma_p_inv and gamma_q_inv

### Bounds

| Regime | Bound | not-CR (p / q) |
|---|---|---|
| very small x, closed form (x·(1+a) < 2^−60) | <!-- claim: gammainv.deep_small --> 1 ULP (CR except near-ties; erratum) | 0.05% / 0.00% |
| a < 20, tail targets | <!-- claim: gammainv --> 1 ULP | 0.28% / 0.09% |
| a < 20, targets near the median | <!-- claim: gammainv --> 1 ULP (0 measured) | 0.00% / 0.00% |
| 20 ≤ a ≲ 3·10^34 | <!-- claim: gammainv --> 1 ULP | 0.16% / 0.38% |
| a ≳ 3·10^34 | <!-- claim: gammainv --> 1 ULP | 0.08% / 0.08% |
| input above ½ | <!-- claim: gammainv --> 1 ULP (0 measured) | 0.00% / 0.00% |
| subnormal and zero results | <!-- claim: gammainv.deep_small --> 1 ULP (CR measured; erratum) | 0.00% |

Identical on every validated leg. The not-CR rates can differ by a few rows
between tiers with and without FMA.

### Exceptions and caveats

- **Both sides of the median carry the full relative bound.** An input s > ½ is
  replaced by 1 − s, which is exact by Sterbenz, so the answer never comes from
  a subtraction.
- **Very large a.** For a ≳ 3·10^34, P runs from 0 to 1 within a few ulps of
  x = a, so the answer is a or a neighbor of it, within the 1-ULP bound.
  Above ≈ 5·10^35 the whole transition fits inside half an ulp, and x = a is the
  correctly rounded answer for every interior input.

### Special values

These match SciPy. p = 0 gives +0 and p = 1 gives +inf, mirrored for q. Inputs
outside [0, 1], a ≤ 0 and a = +inf give NaN. NaN propagates from either argument
with its payload.

### Method

Each lane gets an analytic seed, then three safeguarded Newton steps in log
space on the **logit** m = ln P − ln Q, which is continuous at the median and
saturates nowhere. The kernel assembles the logit and its slope, unrounded, from
the forward gamma family's own region code, so the whole underflow range stays
usable. Very small results come from exp((ln p + lnΓ(1+a))/a) in dd, with one
rounding.

### Evidence

- The reference has 15,698 base rows. With the strata appendix it has 12,408
  p-side and 10,466 q-side rows.
- No library provides a baseline for the inverse, so every row is
  **bracket-certified**: the forward function changes sign across the exact
  half-ulp neighbors of the stored double, at 60 digits and again at 100. Rows
  of the closed form are certified in log space. Rows with a ≥ 10^16 must also
  agree with a second, independently anchored asymptotic route.
- The generator must reject four known-bad rows on every run before it writes
  anything.

### Errata

<!-- TWIN: "beta_p_inv and beta_q_inv", Erratum (deep-small, subnormal and x = 1 results, v1.1.0) -->
**Erratum (deep-small and subnormal results, v1.1.0).** Through v1.0.x the
closed-form and the subnormal-and-zero cells read correctly rounded (0 ULP),
while the gate was always 1 ULP. The bound for both is 1 ULP, as for the beta
inverses. No release met the old one. Both witnesses are now reference rows:

- In the closed form, gamma_p_inv(0x1.570f4055140d5p-3, 0x1.bea0e967ed1fap-11)
  is 1 ULP off (0.501 ulp real), a near-tie.
- gamma_p_inv(0x1.88b12f89a20c8p-4, 0x1.013a295afed95p-103) returned +0, but the
  root lies about 2e-17 ulp above 2^−1075, so the smallest subnormal is the
  correctly rounded value. The kernel now returns it.

## beta_p_inv and beta_q_inv

### Bounds

| Regime | Bound |
|---|---|
| very small x or 1−x, closed form | <!-- claim: betainv --> 1 ULP (erratum) |
| small parameters | <!-- claim: betainv --> 1 ULP |
| ridge (Temme) | <!-- claim: betainv --> 1 ULP |
| gamma limit, max(a,b) ≳ 10^6 | <!-- claim: betainv --> 1 ULP |
| ν = ab/(a+b) ≥ 10^31 | <!-- claim: betainv --> 1 ULP |
| whole transition within 1 ulp of x | <!-- claim: betainv.B --> ≤ 2 ULP from the certified answer |
| ill-conditioned, κ > 2^18 | backward error ≤ 1 ulp(p), see below |
| subnormal x and x = 1 results | <!-- claim: betainv --> 1 ULP (erratum) |

Identical on every validated leg.

### Exceptions and caveats

**Ill-conditioned quantiles carry a backward bound.** Where both parameters are
tiny, the density is nearly zero across the whole interior, and the quantile's
condition number κ = p/(x·f(x)) grows without bound. No finite-precision
algorithm can fix x to 1 ulp there. Above κ ≈ 2^18 the guarantee is a **backward
error**: the returned x is the exact quantile of a probability within one ulp of
the input. Below that κ the 1-ULP forward bound applies. The limit is a property
of the function, not of the kernel, and corvus.h states the same line.

**Very large ν.** For ν ≳ 10^35 the entire transition happens inside one ulp of
the mean a/(a+b), so the mean is the correctly rounded answer for every interior
input. Rows past that boundary are certified against the neighbors of the
answer. The evidence reports everything from ν ≥ 10^31 separately, so that these
easy rows do not dilute the other figures.

### Special values

- p = 0 gives +0 and p = 1 gives 1, mirrored for q.
- One degenerate parameter puts all the mass at one endpoint, which is then
  every quantile: a = 0 or b = +inf gives +0; b = 0 or a = +inf gives 1.
- Both parameters in {0, +inf}, a negative a or b, and p outside [0, 1] give
  NaN. NaN propagates from any argument with its payload.

### Using it

For a quantile near 1, call `beta_p_inv(b, a, q)` to get 1−x at full relative
precision. Neither end of [0, 1] then loses anything. The input side is flipped
exactly, s = min(p, 1−p), and the kernel uses I_x(a,b) = 1 − I_{1−x}(b,a) to
solve for whichever of x and 1−x is small.

### Method

As for the gamma inverses, each lane gets an analytic seed and then safeguarded
Newton steps on the **logit** m = ln P − ln Q: four always, and up to four more
while any lane in the vector is still moving. The forward evaluation reuses the
forward beta family's region code in log space, so the whole underflow range
stays usable out to parameters at 10^308. Very small results come from a closed
form in dd with one rounding.

### Evidence

- The reference has 17,799 base rows. With the strata appendix it has 12,900
  p-side and 12,566 q-side rows. Every row is **bracket-certified** as for the
  gamma inverses, except that rows where both parameters are tiny are certified
  in backward error, because no bracket in x exists there.
- 752 rows carry the backward bound. For each, bisection in mpmath finds the
  doubles whose true forward value is within 1 ulp of the input probability. The
  kernel's x must be one of them, and all 752 are.
- Rows with huge ν must agree with a second, independently anchored route. A
  faster series evaluator covers the tiny-parameter strata; its worst
  disagreement with the full oracle is 4·10^−59.
- The generator must reject five known-bad rows on every run before it writes
  anything. It declines rows it cannot certify.

### Errata

<!-- TWIN: "gamma_p_inv and gamma_q_inv", Erratum (deep-small and subnormal results, v1.1.0) -->
**Erratum (deep-small, subnormal and x = 1 results, v1.1.0).** The closed-form
cell and the subnormal and x = 1 cell once read "0 ULP — correctly rounded". The
bound for both is 1 ULP. No release met the old one: the gate was always 1 ULP,
and 1 ULP is what was measured.

## i0, i1, i0e, i1e

### Bounds

The same bounds apply to all four functions.

| Region | Bound | Note |
|---|---|---|
| series, \|x\| ≤ 8 | <!-- claim: bessel --> 1 ULP | ≤ 0.11% not-CR on dense [6, 8], near-ties only, largest real error 0.506 |
| tail, \|x\| > 8 | <!-- claim: bessel --> 1 ULP | ≤ 16% not-CR; i0e and i1e verified through DBL_MAX |
| overflow boundary of i0 and i1 | exact | the last input with a finite result returns it; one ulp above gives ±inf |

These hold on every tier, with no conditioning caveats.

### Exceptions and caveats

**Exact midpoints for |x| < 2^−1021.** There x = m·2^−1074, and x/2 is an exact
rounding midpoint when m is odd. The next series term decides the side:
i1 = x/2 + x³/16 + … rounds away from zero, and i1e = x/2 − x|x|/2 + … rounds
toward zero. The kernels round such midpoints to even instead. The result is 1
ULP off (0.5 ulp real) at 212 of the reference's 406 odd-m i1 rows and 254 of
its 469 odd-m i1e rows, the same on every tier. That is inside the 1-ULP bound.

### Special values

- i0(0) = i0e(0) = 1 and i1(±0) = i1e(±0) = ±0, all exact.
- i0(±inf) = +inf, i0e(±inf) = +0, i1(±inf) = ±inf, i1e(±inf) = ±0
- i0 overflows above 0x1.64fe5304e83e4p+9 ≈ 713.98691 and i1 above
  0x1.64fe69ff9fec7p+9 ≈ 713.98761.
- i0e and i1e never underflow on finite doubles; the minimum is ≈ 3·10^−155 at
  DBL_MAX.
- NaN propagates with its payload.

### Using it

For the von Mises distribution, with measured errors:

- **log I0(κ)** is `log(i0e(x)) + x`. Its relative error is < 1 ulp for x ≳ 4
  (0.90 on [4, 50]) and reaches 1.7 ulp on [2, 4]. Below x ≈ 4 its absolute
  error is ≤ 4·10^−16, which suffices for a log-density. The relative error is
  unbounded toward 0, where log I0 → 0; accuracy there would need a dedicated
  kernel. The absolute error grows with x.
- **A(κ) = i1e/i0e**, because the exponential scalings cancel exactly. The two
  1-ULP factors and the division give a measured error ≤ 2.5 ulp.
- **Higher orders I_j for the CDF series**: use Miller's backward recurrence,
  seeded at j_max + ~15, on scaled values normalized by i0e. It delivers the
  series to ≤ 5·10^−16 absolute for κ ∈ [0.5, 1000]. Do not use the forward
  recurrence from I0 and I1, which is unstable.

### Method

For |x| ≤ 8 the kernel sums the all-positive power series in q = x²/4, with
eight dd leading coefficients and a correction for the rounding of q. For
|x| > 8 it uses its own Chebyshev fit of e^−x I_ν(x)·√(2πx) in 1/x, of degree 26
with a dd last step. i0 and i1 there multiply the scaled form by e^|x| in dd and
scale last, so they saturate exactly at the boundary doubles above.

### Evidence

- The reference has 18,462 base rows. The oracle is mpmath's `besseli` at 40 and
  80 digits, with escalation to 150. An independent series and asymptotic route
  and a separate 52-row check confirm it.
- Three independent derivations of the overflow boundaries agree bit for bit,
  and all 220 rows that step across them match exactly.
- The midpoint rows for |x| < 2^−1021 are stated by the sign rule above, because
  no oracle precision can resolve the excess.

## lbeta

### Bounds

| Region | Bound | Note |
|---|---|---|
| \|ln B\| ≥ 1 | <!-- claim: lbeta.relative --> 1 ULP | |
| \|ln B\| < 1, around the zero curve through (1, 1) | <!-- claim: lbeta.abs --> 2^−53 absolute | |
| a = 1 or b = 1 | <!-- claim: lbeta.unit --> correctly rounded on every reference row | relative at every magnitude |
| both parameters huge, min > 2^990 | <!-- claim: lbeta.relative --> 1 ULP | 0 measured on the reference; true values below −DBL_MAX round to −inf exactly |

### Exceptions and caveats

**The absolute band.** ln B passes through zero along a curve through (1, 1),
where the result is ill-conditioned in relative terms. Near (1, 1) but off the
lines a = 1 and b = 1, the absolute error floors near 2^−74. The relative error
there grows as ln B → 0 and stays inside the 2^−53 absolute band. On the two
lines themselves ln B = −ln x in closed form, and the kernel takes one log.

**Correct rounding is not promised elsewhere.** The largest real error is pinned
at 0.53 for |ln B| ≥ 1 and 0.52 for huge parameters.

**Domain.** lbeta takes finite a, b > 0. SciPy's betaln also accepts negative
arguments, through |Γ|; corvus deliberately does not.

### Special values

lbeta(1, 1) = +0. Arguments outside the domain, infinities included, give NaN. A
NaN result is a fresh quiet NaN: unlike the other functions, lbeta does not
preserve the payload.

### Using it

BetaBinomial log-PMF code uses differences of ln B. Each term carries 1 ULP
(2^−53 absolute near ln B = 0), so a difference errs by the subtraction's
cancellation plus about 1 ULP per term.

### Method

ln B = lgamma(a) + lgamma(b) − lgamma(a+b), assembled in dd from the same pieces
as beta_p's prefactor. That removes the a+b cancellation analytically, which a
naive sum of three lgammas suffers at large parameters. The result is symmetric
in (a, b) by construction. Above min = 2^990 a prescaled Stirling difference
takes over, because the main form's terms would overflow first. Only nearly
equal huge parameters can reach −inf; at a = b the crossing is at
a ≈ 1.2968·10^308.

### Evidence

- On each of the lines a = 1 and b = 1, 280,000 random points, subnormals
  included, are correctly rounded on AVX3_ZEN4, SSE4 and SSE2.
- The reference set is correctly rounded except for near-ties. A 1,000-row
  full-mantissa stratum on [0.25, 4]² reads 0.3–0.4% not-CR on every tier, with
  1 ULP at most. 44 rows step bit by bit across the −inf boundary.
- The oracle is a sum of mpmath loggamma values whose precision scales with the
  size of the terms, because two huge parameters cancel ~89 digits.
  mp.log(mp.beta) agrees with it to 2.6·10^−44 at worst. A separate 18-row check
  includes −inf rows, verified again at 400 digits.

### Errata

**Erratum (whole function, v1.1.0).** Through v1.0.x lbeta was documented and
gated as correctly rounded (0 ULP; 0.5·2^−53 absolute). The bound is 1 ULP, and
2^−53 absolute in the band. No release met the old one, because of near-ties:
lbeta(0x1.5c788bfb641a0p+1, 0x1.5f0d82e6d1d90p+0) is 1 ULP off, and
lbeta(0x1.62f92a1b0bb25p+0, 0x1.9546088f2e3ccp+0) is off by 0.5012·2^−53
absolute. Both are 0.5012 ulp real on every tier. The gates had held 0 only
because the reference set held no such row. Both witnesses are now reference
rows.

## cos and sin

### Bounds

| Region | Bound | not-CR |
|---|---|---|
| \|x\| ≤ 2^23 | <!-- claim: trig --> 1 ULP | 1.2% of base rows; cos 3.5%, sin 2.5% on full-mantissa \|x\| in [1/2, 2^23) |
| \|x\| > 2^23 | <!-- claim: trig --> 1 ULP | ≤ 0.6% |

These hold for both functions over the full double range on every validated
tier, with and without FMA. There is no cutoff: 2^23 separates two methods and
does not limit the input.

### Special values

cos(±0) = 1 and sin(±0) = ±0, both exact. cos(±inf) and sin(±inf) are NaN.
sin(−x) = −sin(x) and cos(−x) = cos(x), bit for bit. NaN propagates with its
payload.

### Method

Both functions reduce |x| = n·(π/2) + r and evaluate shared polynomials in
u = r². For |x| ≤ 2^23, π/2 is split into 30-bit parts, so every n·part product
is exact even without FMA. Beyond that a vectorized Payne–Hanek reduction takes
over. Its products and sums are exact, so cancellation costs nothing: r is good
to ~2^−93 relative even at the deepest cancellation. No tier falls back to a
scalar libm.

### Evidence

- The two functions share 14,630 base rows. With the strata appendix cos has
  18,382 rows and sin 18,376. The gate applies separately to small and huge |x|
  and to each sign.
- For |x| ≤ 2^23 the base rows are mostly structured points, such as neighbors
  of k·π/2. The full-mantissa figures come from a 2,000-row stratum. Misses
  concentrate where |r| nears π/4, at ~11% in the last decile; none of the
  ~7,100 rows per function next to a multiple of π/2 misses.
- For |x| > 2^23 the rows include every exponent's worst cancellation and
  binary64's worst case overall (|r| = 2^−60.89 at e = 849).
- The oracle is mpmath at 0.302·e + 80 digits, with a sample verified again at
  twice that precision. It agrees bit for bit with independently generated test
  vectors from corvus's consumer libraries at every shared finite point.

## exp, log, log1p

### Bounds

| Function | Region | Bound |
|---|---|---|
| exp | normal results | <!-- claim: exp.normal --> 0 ULP: correctly rounded except within ~2^−15 ulp of a tie |
| exp | subnormal results | <!-- claim: exp.subnormal --> 1 ULP |
| exp | overflow, underflow to zero | exact +inf, exact +0 |
| log | all x > 0, subnormals included | <!-- claim: log --> 0 ULP: correctly rounded on every reference row |
| log1p | all x > −1 | <!-- claim: log --> 0 ULP: correctly rounded on every reference row |

### Exceptions and caveats

- **Near-ties.** The theoretical statement for all three functions is "correctly
  rounded except within ~2^−15 ulp of a rounding tie". That is the window the
  audited error of the dd cores supports (2^−68.4 relative for exp, 2^−67.88 for
  log). For log1p below 2^−30 the window is ~2^−23.
- **The known case** is exp(2^−53), the one such tie among the reference's
  normal results. The gate counts and allows it.
- **Subnormal exp results** have a design bound of ~0.75 ulp in the output's own
  ulp; 0.7495 is measured in the top subnormal binade.

### Special values

- exp(±0) = 1, exp(−inf) = +0, exp(+inf) = +inf
- log(1) = +0, log(±0) = −inf, log(x < 0) = NaN, log(+inf) = +inf
- log1p(±0) = ±0, log1p(−1) = −inf, log1p(x < −1) = NaN, log1p(+inf) = +inf
- NaN propagates with its payload.

**Deliberate deviation: signaling NaN, in every function.** corvus returns a
signaling NaN input with its bits unchanged. It does not quiet it, unlike a C99
libm, which returns a quiet NaN. Preserving the payload is the contract, and
corvus never inspects the quiet bit. It still raises invalid, because the NaN
passes through its arithmetic; the flag is checked on every x86 tier but not on
NEON. The unchanged bits are confirmed on every x86 tier and on NEON. The one
exception is lbeta, which returns a fresh quiet NaN.

### Method

exp and log first run a plain computation on the dd path's tables, and CRlibm's
rounding test certifies each lane. A lane that fails, and every special or
out-of-range lane, takes the dd path. Correctly rounded results are unique, so
the fast path changes no result.

The dd path is a thin layer over `exp_dd` and `log_dd` with one rounding. log1p
always takes it, passing TwoSum(1, x), exact for every double, to the log core.
Below 2^−30 a dedicated series replaces it.

### Evidence

- exp has 12,489 rows with normal results, log 17,257 rows and log1p 17,976.
  Rows step ±160 ulps across each of exp's three crossovers, which all land at
  the correctly rounded thresholds.
- 3,968 of the log1p rows are full-mantissa inputs below 2^−30, of both signs.
  The dedicated series is correctly rounded on all of them. The plain dd path
  misrounds 41, which shows that the test can fail.
- Results are the same, region for region and row for row, on native AVX3_ZEN4
  and the SSE2 cap. The fast path matched the dd path bit for bit on NEON over
  4·10^6 stress inputs per function.
- The oracle is mpmath at 60 digits, checked again at twice the precision.

## expm1 and log1pmx

### Bounds

| Function | Region | Bound | Rows |
|---|---|---|---|
| expm1 | \|x\| ≤ 2^−6 | <!-- claim: expm1 --> 0 ULP, correctly rounded | 9,592, down to subnormal inputs, where expm1(x) = x |
| expm1 | \|x\| > 2^−6 | <!-- claim: expm1 --> 0 ULP, correctly rounded | 8,754, including the exact −1 for x ≤ −38 |
| expm1 | overflow | exact +inf | 190, within ±160 ulps of the threshold |
| log1pmx | \|x\| < 2^−480 | <!-- claim: log1pmx --> 0 ULP, correctly rounded | 5,426, including subnormal results and underflow to −0 |
| log1pmx | \|x\| ≤ 1/16 | <!-- claim: log1pmx --> 0 ULP, correctly rounded | 6,851 |
| log1pmx | −1 < x < −1/16 | <!-- claim: log1pmx --> 0 ULP, correctly rounded | 4,966, down to 1 + x = 2^−53 |
| log1pmx | x > 1/16 | <!-- claim: log1pmx --> 0 ULP, correctly rounded | 5,056, up to DBL_MAX |

"Correctly rounded" means on every reference row. The results are identical on
AVX3_ZEN4, AVX2, SSE4, SSSE3, SSE2 and NEON. Both functions are public since
v1.2.0.

### Exceptions and caveats

The theoretical statement is "correctly rounded except near a rounding tie":
within ~2^−11 ulp for expm1 above |x| = 2^−6, and ~2^−15 ulp for expm1 below it
and for log1pmx. No reference row lies in its window.

### Special values

- expm1(±0) = ±0, expm1(−inf) = −1, expm1(+inf) = +inf
- log1pmx(±0) = +0, log1pmx(−1) = −inf, log1pmx(x < −1) = NaN,
  log1pmx(+inf) = −inf
- NaN propagates with its payload.

### Method

Both are thin layers over internal dd functions (src/dd_special-inl.h). expm1
uses a dd series for |x| ≤ 2^−6. Above that it subtracts 1 from the exp core's
result in dd, which amplifies the core's error by up to ~65× and sets the wider
near-tie window. log1pmx(x) = log1p(x) − x uses the alternating series for
|x| ≤ 1/16 and otherwise log(1 + x) − x in dd, with 1 + x captured exactly. For
|x| < 2^−480 it forms x²/2 at a 2^600 prescale and rounds once, because x² nears
the subnormal range.

### Evidence

- The oracle is mpmath at 60 digits, checked at twice the precision. log1pmx
  adds twice the decimal exponent of 1/|x|, because log1p(x) − x cancels to
  x²/2. A second oracle for each shares no mpmath routine with the first.
- With the |x| < 2^−480 branch disabled, 645 of its 5,426 rows (11.9%) are 1 ULP
  off, which shows that the test can fail.

## exp_dd (internal)

The kernel under exp, expm1, the erfc tail and others. It returns a dd value.

### Bounds

**Max 2^−68.4 relative** on the 7651-point dd reference set, or about 2^−15 ULP.
Rounding the result to a double is therefore correct unless the exact value lies
within 2^−15 ULP of a tie.

| Result | Bound after rounding | Not CR |
|---|---|---|
| normal | 1 ULP | 10 of 6692 (0.15%) |
| subnormal | 1 ULP | 9 of 931 (0.97%) |
| flushed to zero | exact | |

### Method

Cody–Waite reduction k = round(x·N/ln2) with N = 128, a dd table of 2^(j/N), and
a Taylor series to r⁶ for e^r − 1. The result stays in mantissa and exponent
form, so a caller can apply its own factors before the scaling rounds anything.

### Evidence

The kernel is bit-identical on the tiers without FMA too: all five validated
tiers report 2^−68.45 at x = −696.994. The oracle holds each value as a dd pair,
because rounding to a double would hide most of the accuracy the kernel
provides.

## log_dd (internal)

The kernel under log, log1p, lgamma and others. It returns a dd value.

### Bounds

**Max 2^−67.88 relative** on the 7273-point dd reference set, identical on every
validated tier and under both compilers. Rounded to a double, it is **correctly
rounded at every point of the set**, including the 652 points with 0.5 < x < 2,
where log is small and relative accuracy is hardest.

### Exceptions and caveats

The domain is positive normal doubles. Zero, negatives, Inf and NaN are the
caller's responsibility: nothing reads out of bounds, but the value in such a
lane is unspecified. Subnormal arguments go through `LogDdAny`, which lifts them
into the normal range by an exact power of two and removes the scaling in dd.
lgamma uses that path for x → 0⁺ and for |x − round(x)| at a negative subnormal
argument.

### Method

x = 2^k·m with the mantissa **centered on 1**. j comes from the top 7 bits of m,
r = R_j·m − 1, and log(x) = k·ln2 + L_j + log1p(r), with ln2 and L_j = −log(R_j)
as dd constants.

- **r is exact**: R_j·m rounds to within 2^−7 of 1, so subtracting 1 is exact,
  and the product's residual is kept.
- **x near 1 needs no special case.** Centering keeps k = 0 there, and the table
  slots next to m = 1 have R_j = 1 and L_j = 0 exactly, so nothing cancels.
