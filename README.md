# corvus

[![CI](https://github.com/OldCrow/corvus/actions/workflows/ci.yml/badge.svg)](https://github.com/OldCrow/corvus/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/OldCrow/corvus)](https://github.com/OldCrow/corvus/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

SIMD-vectorized statistical special functions for C++20, with runtime
multi-target dispatch. Fills the gap between basic-transcendental SIMD
libraries (SLEEF, Highway's contrib math) and SciPy-level special-function
coverage: erf/erfc and their inverses, lgamma, lbeta, digamma/trigamma,
regularized incomplete gamma and beta and their inverses, modified Bessel
I0/I1 with scaled variants, and an accuracy-first elementary family
(exp, expm1, log, log1p, log1pmx, cos, sin — full double range, no domain
cutoffs) — the functions that gate vectorized statistical CDFs, quantiles, and
maximum-likelihood fitting.

**Status: production.** All 27 functions are clean-room kernels
validated against a correctly-rounded mpmath oracle on every SIMD tier
available across the development fleet — AVX-512 (`AVX3`, `AVX3_DL`,
`AVX3_ZEN4`), AVX2, SSE4, SSSE3, SSE2 and NEON, each on native silicon.
The per-tier validation matrix lives in
[docs/ACCURACY.md](docs/ACCURACY.md). The public API is reviewed and
stable; [docs/VERSIONING.md](docs/VERSIONING.md) states exactly what
that promises — and what it deliberately does not.

- `erf`: <!-- claim: erf --> max 1 ULP over the full domain.
- `erfc`: <!-- claim: erfc.core erfc.subnormal --> max 1 ULP for |x| <= 6 and for subnormal results; <!-- claim: erfc.tail --> max 2 ULP in
  the tail, where what remains is the tail polynomial's fit, not the
  exponential.
- `lgamma`: <!-- claim: lgamma.pos --> max 1 ULP across the positive axis — including arbitrarily
  close to the zeros at x = 1 and x = 2, which are exact. <!-- claim: lgamma.table --> It is correctly rounded on
  5/2 < x < 8, except within ~2^-12 ulp of a rounding tie, and <!-- claim: lgamma.stirling -->
  correctly rounded throughout the Stirling
  region, except within ~2^-15 ulp of one. On the negative axis the bound is <!-- claim: lgamma.neg -->
  1 ULP where |lgamma| >= 1 and <!-- claim: lgamma.neg_abs --> 2^-53 absolute below that, because lgamma
  has infinitely many zeros there with no closed form.
- `erfinv` / `erfcinv`: <!-- claim: erfinv --> max 1 ULP everywhere, including subnormal results
  down to the far tail (`erfcinv` reaches x up to ~27.2; `erfinv` never
  leaves x < 6). Useful directly as the normal quantile:
  `probit(p) = -sqrt(2)*erfcinv(2p)`.
- `gamma_p` / `gamma_q` (regularized incomplete gamma): <!-- claim: gamma.R3.dir --> max 2 ULP on the
  directly computed (smaller) side over the whole (a, x) plane, and every
  bound is relative — the routing always computes the smaller of P/Q
  directly, so tiny values keep full relative accuracy down to (and
  through) the subnormals, including Q for arbitrarily small a.
- `beta_p` / `beta_q` (regularized incomplete beta): <!-- claim: beta.R3.dir --> max 3 ULP on the
  directly computed (smaller) side over the whole (a, b, x) domain — the
  continued-fraction region is <!-- claim: beta.R2.dir --> 1 ULP, the gamma-limit slice <!-- claim: beta.GL -->
  1 ULP (measured correctly rounded except near-ties), the Temme ridge
  carries the 3; per-region cells in
  docs/ACCURACY.md — with the same always-compute-the-smaller-side
  relative guarantee as the gamma pair, down to subnormal results and out
  to parameters at the ends of the double range. The reference set is
  additionally certified by an independent verification harness, and every
  target passes a monotonicity post-pass plus dense sweeps across all ten
  routing seams.

- `digamma`: <!-- claim: digamma --> max 1 ULP over the full real axis wherever |ψ| ≥ 1 —
  including arbitrarily close to the positive root x₀ ≈ 1.4616, which the
  kernel reproduces through a double-double product form despite the root
  being irrational — and <!-- claim: digamma.neg_abs --> 2^-53 absolute near the negative-axis zeros,
  where the reflection's terms cancel by ~49 bits and a plain-double
  assembly would keep only 3–4 correct bits.

- `trigamma`: <!-- claim: trigamma --> max 1 ULP over the full real axis (on (0, 1) <!-- claim: trigamma.pos01 -->
  1 ULP too, measured correctly rounded on the reference set except
  near-ties) — under a single relative metric everywhere: ψ₁ is a sum of
  squares with no zeros on either axis, so unlike lgamma and digamma no
  absolute-error band exists, even near the reflection's poles.

- `gamma_p_inv` / `gamma_q_inv` (inverse regularized incomplete gamma —
  directly the Gamma-distribution quantile): <!-- claim: gammainv --> max 1 ULP over the whole
  (a, p) domain, on both sides of the median (the solve-side switch is
  exact); its deep-small closed form, subnormal and zero results included, is <!-- claim: gammainv.deep_small -->
  1 ULP, measured correctly rounded on the reference set except
  near-ties. Since no
  library baseline exists for the inverse, every reference row is
  individually bracket-certified: the stored answer is proven to be the
  correctly rounded inverse of its exact double input.

- `beta_p_inv` / `beta_q_inv` (inverse regularized incomplete beta —
  directly the Beta-distribution quantile): <!-- claim: betainv --> max 1 ULP over the whole
  (a, b, p) domain (<!-- claim: betainv.B --> 2 ULP only where the entire 0→1 transition sits
  inside one or two ulp of x, so neighbouring doubles are equally
  correct), subnormal and endpoint results within the same 1 ULP, and BOTH ends of [0, 1] lossless — the kernel always solves
  for whichever of x, 1−x is small, so `beta_p_inv(b, a, q)` returns
  1−x at full relative precision (SciPy's `betaincinv`, for
  comparison, degrades to ~10¹¹ ULP near 1). Where both parameters
  are tiny the quantile itself is ill-conditioned (the density is
  ~zero across the interior); there the guarantee switches to a
  backward bound — the returned x inverts a probability within 1 ulp
  of the input — which is the statistically meaningful contract, and
  the measured backward error is 0.000 ulp. Every reference row is
  individually bracket-certified, as with the gamma inverse.

- `lbeta` (ln B(a,b)): <!-- claim: lbeta.relative --> max 1 ULP wherever |ln B| >= 1 and <!-- claim: lbeta.abs -->
  2^-53 absolute in the ill-conditioned band around ln B's zero
  curve (it was documented as correctly rounded through v1.0.x; near-ties
  round either way — the erratum is in docs/ACCURACY.md). Computed through the
  beta family's double-double lgamma-difference machinery, so the a+b
  cancellation that degrades a naive lgamma(a)+lgamma(b)-lgamma(a+b)
  assembly at large parameters is removed analytically. Positive
  finite parameters only (else NaN); saturates to -inf exactly where
  the true value leaves the double range.

- `i0` / `i1` / `i0e` / `i1e` (modified Bessel functions of the first
  kind, orders 0 and 1, plain and exponentially scaled): <!-- claim: bessel --> max 1 ULP over
  the full real axis — every function, every region, every tier, with
  no conditioning caveats. The unscaled forms saturate to ±inf exactly
  at the measured overflow boundary (|x| ≈ 713.99); the scaled forms
  stay finite to DBL_MAX and never underflow. For von Mises work:
  log I0(κ) composes as `log(i0e(x)) + x` and A(κ) as `i1e/i0e`; see
  docs/ACCURACY.md for their measured accuracy and the recipes, including
  stable higher-order I_j for the CDF series.

- `exp` / `log` / `log1p`: <!-- claim: log --> **log and log1p correctly rounded on every
  reference row (0-ULP gates); <!-- claim: exp.normal --> exp correctly rounded on normal
  results except within ~2^-15 ulp of a rounding tie** (exp(2^-53) is one), <!-- claim: exp.subnormal --> 1 ULP in the subnormal band, with overflow to
  +inf and gradual underflow to +0 crossing at the correctly rounded
  thresholds (exp(−inf) = +0 exactly). Thin assemblies over corvus's
  audited internal double-double cores — nothing here depends on the
  backend's or the platform's math library.

- `expm1` / `log1pmx` (log1p(x) − x): <!-- claim: expm1 --> **expm1 correctly rounded** and <!-- claim: log1pmx -->
  **log1pmx correctly rounded on every reference row** (0-ULP gates), the
  near-tie window ~2^-11 ulp for expm1 above |x| = 2^-6. Relative
  accuracy where e^x − 1 and log1p(x) − x cancel, which is what the
  lower tails of exponential-family CDFs and large-shape Gamma densities
  need. log1pmx rounds its x²/2 regime once onto the subnormal grid.

- `cos` / `sin`: <!-- claim: trig --> max 1 ULP over the **full double range** on every tier —
  including the non-FMA tiers — with no domain cutoff and no per-lane
  libm fallback: |x| ≤ 2^23 uses an exact-split quadrant reduction, and
  beyond it a vectorized Payne–Hanek reduction certified at every
  exponent's worst reduction cancellation, including binary64's global
  worst case. sin(−x) is the exact bit-for-bit negation of sin(x), and
  sin(±0) = ±0, by construction.

Both transcendental cores the kernels need (`exp_dd`, `log_dd`) are
corvus's own, so no accuracy-critical path depends on the backend's math
library.

## Design

- **Public API is std-only.** `std::span` in, `std::span` out, plus a
  `double f(double...)` scalar entry point for every function (same bits as
  the span form; for callers with one point). The SIMD
  backend (Google Highway) is an implementation detail hidden behind a
  ~40-op internal facade, sized so it can later be reimplemented on
  `std::simd` without touching kernel code.
- **Runtime dispatch.** One binary serves SSE2 through AVX-512 and NEON;
  dispatch selects the best available tier at runtime, and
  `corvus::limit_target()` can hold it to a lower one.
- **Audited accuracy.** Every kernel documents its approximation source and
  accuracy bound; corvus claims a bound per SIMD tier only after
  validating on native silicon (not emulation).
- **Clean provenance.** Clean-room implementations only; MIT licensed.

The shape behind those claims — each band resting on the one below it, with
`hn::` confined to the single facade file that makes the backend swappable:

![corvus internal layering](docs/architecture-layers.svg)

Layer-by-layer detail, and the boundary rules that are actually enforced
rather than aspirational, are in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

**New to the library?** [docs/USER-GUIDE.md](docs/USER-GUIDE.md) is the place
to start: what corvus does and does not provide, how to call it, and — the part
worth reading before you write anything — why a 1-ULP function does not give
you a 1-ULP result, and how to pick the right member of each function pair so
that it does.

### On performance

Accuracy is the claim here; throughput is not. corvus reaches its bounds by
carrying double-double intermediates through the hard regions, and that is
genuine extra work rather than something vectorization makes free. What
vector width buys is amortization across lanes, so any advantage grows with
the vector and is close to nothing at two lanes.

Expect the margin to vary a lot — and to depend on which libm you are
comparing against as much as on which part of the domain you are in. On
one machine, lgamma's best and worst bands measure a factor of 3.7
apart against the same baseline. A single number for "how much faster
is it" would hide that spread rather than summarize it. Where the
work is genuinely harder the margin narrows, and that cost is forced by the
accuracy target rather than chosen — lgamma's Stirling switchover sits at
X0 = 8 because accuracy puts it there, not because it was tuned.

At v1.2.0 the measurements hold on quiet-machine release builds across
four machines, each with its own SIMD tier and system libm. A figure means
something only with all three named, so each column carries them:

| | Zen 4 | Kaby Lake | Apple M1 | Ivy Bridge |
|---|---:|---:|---:|---:|
| SIMD tier (lanes) | AVX-512 (8) | AVX2 (4) | NEON (2) | SSE4 (2), no FMA |
| compared against | UCRT | Apple x86 libm | Apple arm64 libm | glibc |
| `cos` / `sin` | 8.4–8.5× | 6.7–7.2× | 5.0–5.2× | 2.8× |
| `lgamma`, across its bands | 1.9–7.1× | 0.4–0.9× | 0.4–1.4× | 0.3–1.5× |
| `log` | 1.5× | 0.44× | 0.66× | 0.56× |
| batching gain, no libm involved | 3.1–17.8× | 2.1–5.0× | 1.4–2.4× | 1.2–2.3× |

Read down a column, not across a row: each column has a different libm as
its baseline, as well as a different lane count and core.

- `cos`/`sin` lead every libm measured, at 1 ULP over the full double
  range, and the lead shrinks with the lane count.
- `lgamma` lands on opposite sides of 1.0 depending on the baseline: ahead
  of UCRT in every band, behind Apple's libms and glibc in most.
- `log` trails every libm but UCRT, deliberately. It is correctly rounded
  on every reference row, and the baselines it loses to trade exactly that
  away for speed.
- The last row is for the families with no libm counterpart (incomplete
  functions and their inverses, digamma/trigamma, erfinv, Bessel): the
  gain over calling the same kernels one element at a time. It is an upper
  bound against per-call overhead, not a libm comparison. It was measured
  at v1.2.0; v1.2.1 makes the one-element call cheaper (about half on
  Zen 4 for the short kernels, a few percent elsewhere), so the gain is
  now smaller and the row has not been re-measured.
- `lgamma`'s table band (v1.2.0) takes 11 gathers per vector. It still gains
  1.61× on Kaby Lake, the fleet's gather-weak part, but gather cost is
  unmeasured under the Downfall microcode mitigation (Skylake through Ice
  Lake and Tiger Lake) and on AMD before Zen 3. A non-gather x86 variant is
  planned for v1.5.0 (#22).
- x86 without FMA (before Haswell) runs the 2-lane `SSE4` tier, and the
  double-double bands pay for it: per element, `lgamma` near its zeros
  costs 3.55× and `erfc`'s tail 2.65× what they cost on Kaby Lake, where
  the lane count alone predicts 2×.

The full per-machine, per-band record is
[docs/PERFORMANCE.md](docs/PERFORMANCE.md) — start at its §11 synthesis.
If throughput against your own libm on your own hardware is what decides the
question, measure it — what corvus documents, and stands behind, is the
accuracy at vector width.

## Stability and security

- [docs/VERSIONING.md](docs/VERSIONING.md) — what a corvus version
  number promises: API stability, accuracy bounds as contractual
  floors, and what is deliberately not promised (bit-for-bit
  reproducibility across releases, ABI, performance).
- [SECURITY.md](SECURITY.md) — how to report a vulnerability
  privately.
- corvus is MIT licensed ([LICENSE](LICENSE)). Distributing corvus
  binaries additionally involves Highway's Apache-2.0 terms;
  [NOTICE](NOTICE) has the details.

## Build

```sh
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

The build uses an installed Highway 1.4 or newer if it finds one and
otherwise fetches a pinned copy at configure time.

### Consuming corvus

Three ways, all producing the same static library. The imported target
carries the C++20 requirement and the Highway dependency, so a consumer
sets neither.

- **Installed package** (recommended): `cmake --install build --prefix
  <prefix>` from a build that used an installed Highway (the install
  rules only exist in that configuration), then

  ```cmake
  find_package(corvus CONFIG REQUIRED)
  target_link_libraries(app PRIVATE corvus::corvus)
  ```

  with `-DCMAKE_PREFIX_PATH=<prefix>` if it is not a system location.
  [consumer_example/](consumer_example/) is exactly this, and CI builds
  and runs it against a fresh install.
- **In-tree**: `add_subdirectory(corvus)` (or `FetchContent` on a tag)
  with `-DCORVUS_BUILD_TESTS=OFF -DCORVUS_BUILD_EXAMPLES=OFF`, then link
  `corvus::corvus` as above.
- **pkg-config**: `pkg-config --cflags --libs corvus` from the installed
  prefix's `lib/pkgconfig`. Highway is listed as a public requirement
  because the archive is static, so the plain flags link.

### Platforms and compilers

corvus needs C++20. Each item has two floors: the **supported** floor is
what CI builds at, and an issue that reproduces only below it may be
closed; below the **enforced** floor configure stops. Between the two,
configure warns that the build is unsupported and goes on.

| Item | Supported | Enforced |
|---|---|---|
| macOS | 15 | 13 (`CMAKE_OSX_DEPLOYMENT_TARGET`, when set) |
| AppleClang | 16 (Xcode 16.0) | 15 (Xcode 15) |
| MSVC | 19.44 (Visual Studio 2022 17.14) | 19.38 (17.8) |
| GCC | 13 | 13 |
| Clang, clang-cl | 17 | 17 |
| CMake | 3.25 | 3.25 |

macOS's supported floor is the releases Apple patches (15, 26 and 27 in
2026-12); a host below macOS 15 warns too. The deployment target is
checked only when you set it, and never forced. The table is the
fleet's, from
[OldCrow/standards](https://github.com/OldCrow/standards/blob/main/CMAKE-HOUSE-STYLE.md#compiler-minimum-version-guards-two-floors);
`cmake/CompilerFloor.cmake` applies it.

CI builds and tests on Linux x86-64 (GCC), macOS arm64 (Apple Clang),
and Windows x86-64 (MSVC and clang-cl), on the images' newest compilers
and again at the AppleClang and MSVC supported floors. Two
Windows-specific points are worth knowing:

- **Without `-G Ninja` you get the Visual Studio generator**, which is
  multi-config: it ignores `CMAKE_BUILD_TYPE`, builds `Debug` by default,
  and needs `--config Release` to build and `-C Release` for `ctest` —
  without the latter, ctest runs no tests at all. Accuracy and performance
  claims only mean anything from an optimized build, so either pass
  `-G Ninja` as above or supply the config explicitly.
- **MSVC cannot reach AVX-512.** Highway places every AVX-512 target on its
  broken list under MSVC, so an MSVC build silently tops out at AVX2. It
  still passes every accuracy gate — the bounds hold on all tiers — but the
  widest vectors go unused. For AVX-512 on Windows, build with `clang-cl`
  (which keeps the MSVC ABI), for which there is a preset — run it from a
  Developer Command Prompt, or any shell where `vcvars64.bat` has been
  sourced:

  ```sh
  cmake --preset windows-clang-cl
  cmake --build build-clangcl
  ```

  mingw-w64 GCC is not currently safe at
  AVX2 or above: GCC 16.1 miscompiles 256- and 512-bit by-value vector
  arguments on the Windows ABI (misaligned stack temporaries — crashes
  depend on call-chain luck; GCC PR 126741, see docs/ENVIRONMENT.md). It
  remains fine for the 128-bit tiers (SSE2/SSSE3/SSE4). corvus's
  configure step therefore refuses mingw GCC when 256-bit or wider targets
  are compiled in (cmake/ToolchainGuard.cmake); cap the build to the
  128-bit tiers to use it. Unguarded, the build would succeed and the
  binary fault, which reads like a bug in your own code.
  `corvus::active_target()` reports the tier runtime dispatch actually
  selected, and is the only reliable way to know.

Accuracy is independent of optimization level: the kernels use explicit,
capability-guarded FMA rather than relying on the compiler to contract, so
Debug and Release produce bit-identical results. It is independent of
your project's floating-point flags because corvus sets its own: its
targets compile with contraction off and fast-math off
(`-fno-fast-math -ffp-contract=off`, or `/fp:precise` on MSVC), after any
`-ffast-math` or `/fp:fast` your `CMAKE_CXX_FLAGS` hand down through
`add_subdirectory` or FetchContent. If something re-enables fast-math
after those flags, corvus refuses to compile (`src/fp_guard.h`) rather
than build a library whose double-double arithmetic is silently wrong.
Your own code can use fast-math; only corvus's translation units need
IEEE semantics.

> **Naming note:** Highway calls AVX-512 "AVX3" — so `HWY_AVX3`,
> `AVX3_DL`, `AVX3_ZEN4`, and `AVX3_SPR` in build output, target lists, and
> `CORVUS_DISABLED_TARGETS` values all refer to AVX-512 feature sets
> (baseline, VL/BW/DQ+VNNI, Zen 4, Sapphire Rapids), not some post-AVX2
> Intel extension of that name. `corvus::active_target()` reports these
> Highway names verbatim.

```cpp
#include <corvus/corvus.h>

std::vector<double> x = ..., y(x.size());
corvus::erf(x, y);
corvus::erfc(x, y);
corvus::lgamma(x, y);
corvus::digamma(x, y);
corvus::trigamma(x, y);
corvus::erfinv(x, y);
corvus::erfcinv(x, y);

std::vector<double> a = ..., p(a.size());  // same length as x
corvus::gamma_p(a, x, p);
corvus::gamma_q(a, x, p);
corvus::gamma_p_inv(a, p, x);              // Gamma quantile: P(a, x) = p
corvus::gamma_q_inv(a, p, x);

std::vector<double> b = ...;               // same length as a and x
corvus::beta_p(a, b, x, p);                // x in [0, 1]
corvus::beta_q(a, b, x, p);
corvus::beta_p_inv(a, b, p, x);            // Beta quantile: I_x(a,b) = p
corvus::beta_q_inv(a, b, p, x);
corvus::lbeta(a, b, p);                    // ln B(a,b)
double p1 = corvus::gamma_p(3.5, 2.0);     // scalar form: every function has one

corvus::i0(x, y);                          // modified Bessel I0, I1
corvus::i1(x, y);
corvus::i0e(x, y);                         // e^-|x| I0(x): full axis, no overflow
corvus::i1e(x, y);

corvus::exp(x, y);                         // elementary family: accuracy-first,
corvus::expm1(x, y);                       //   full double range, correct
corvus::log(x, y);                         //   IEEE edge behavior
corvus::log1p(x, y);
corvus::log1pmx(x, y);                     // log1p(x) - x
corvus::cos(x, y);                         // no domain cutoff -- any finite x
corvus::sin(x, y);
```

Per-function methods, measured ULP bounds, and the validation matrix live
in [docs/ACCURACY.md](docs/ACCURACY.md).
