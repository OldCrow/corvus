#ifndef CORVUS_CORVUS_H_
#define CORVUS_CORVUS_H_

/// \file corvus.h
/// \brief Public API: SIMD-vectorized statistical special functions.
///
/// This is the only installed header. It requires C++20 (std::span is
/// part of the API). The SIMD backend is an implementation
/// detail: no Highway types appear here, and consumers need only link
/// libcorvus. All functions dispatch at runtime to the best SIMD tier the
/// CPU supports (SSE2..AVX-512, NEON).
///
/// Common contract for all batch functions:
///  - `in` and `out` must have the same length. Release builds do NOT
///    check lengths — a shorter span anywhere is undefined behavior
///    (out-of-bounds access). Debug builds assert the contract
///    (HWY_DASSERT in the shared driver), so the mistake fails loudly
///    there instead.
///  - Exact aliasing is allowed (`in.data() == out.data()`); partial overlap
///    is undefined behavior. For functions taking several input spans, ANY
///    subset of the inputs may exactly alias `out`, and inputs may alias
///    each other: the shared driver loads every input block before writing
///    the corresponding output block, in the tail as well.
///  - Zero-length spans are valid: every function is a no-op on them.
///  - When several inputs of a multi-input function are NaN in the same
///    lane, the payload returned is the LAST input span's (argument
///    order) for every function that preserves payloads.
///  - "Payload preserved" means the input NaN's bits are returned unchanged,
///    a signalling NaN included: corvus never sets the quiet bit, unlike C
///    libm, which returns a signalling input quieted. FE_INVALID may still
///    be raised as the signalling NaN passes through arithmetic (it is on
///    x86). The exception is lbeta, which returns a fresh quiet NaN for any
///    NaN input.
///  - Floating-point environment: results and bounds hold with
///    round-to-nearest and exceptions masked. Flush-to-zero and
///    denormals-are-zero (on from the start in a Linux program linked with
///    -ffast-math) change no result: on x86 (any compiler) and on AArch64
///    with GCC or Clang, each call clears them on entry and restores them on
///    return (the thread's MXCSR or FPCR; rounding mode, masks and other
///    bits untouched). Elsewhere, Windows on Arm included, they must be off: some
///    kernels scale tiny values through the subnormal range and would return
///    wrong results for inputs that are not themselves subnormal. Under a
///    directed rounding mode most functions stay within 2 ulp of their
///    round-to-nearest result, but cos and sin on SSSE3 and SSE2 can be off
///    by millions of ulp. Status flags are unspecified: lanes outside a
///    region still run its arithmetic, so a valid input can raise flags
///    (invalid and underflow have been seen), depending on span length and
///    tier. Do not unmask floating-point traps around a call.
///  - No allocation, no exceptions, thread-safe (stateless; the dispatch
///    pointer is resolved on first call). The one exception is
///    limit_target() / clear_target_limit(), which change process-wide
///    dispatch and must not run while another thread is inside corvus.
///  - Accuracy bounds are measured against a correctly-rounded mpmath
///    oracle and enforced per-tier by the test suite; see docs/ACCURACY.md.
///
/// Every function also has a scalar entry point, `double f(double...)`,
/// for callers with one point (a scalar CDF, a quantile solve, a
/// normalising constant). It returns the same bits as the span form on a
/// length-1 span and carries the span form's specials. Each call costs one
/// vector's evaluation of the point's region, so use it for one point and
/// batch a loop through the span form instead.
///
/// Several scalar entry points share a name with a <cmath> function (erf,
/// erfc, lgamma, exp, expm1, log, log1p, cos, sin). Call them qualified,
/// `corvus::erf(x)`: after `using namespace corvus;` an unqualified `erf(x)`
/// is ambiguous with ::erf, and taking `&corvus::erf` needs a cast to pick
/// the span or the scalar overload.

#include <version>
#ifndef __cpp_lib_span
#error "corvus requires C++20: std::span is part of the public API"
#endif

#include <span>

namespace corvus {

// Must match CMakeLists.txt's project(VERSION) — enforced at configure
// time (a mismatch is a FATAL_ERROR).
inline constexpr int kVersionMajor = 1;
inline constexpr int kVersionMinor = 3;
inline constexpr int kVersionPatch = 0;

/// \brief Name of the SIMD target selected by runtime dispatch.
/// \return A static string such as "AVX2", "SSE4", or "NEON". Note Highway
///   names AVX-512 tiers "AVX3" (see README naming note).
[[nodiscard]] const char* active_target() noexcept;

/// \brief Limits run-time dispatch to the named target or lower.
///
/// \param name A target name as active_target() prints it ("AVX2", "SSE4",
///   "NEON", ...). The named target must be compiled into this build of
///   corvus and runnable on this CPU.
/// \return true if dispatch now selects `name` (active_target() returns it
///   and every function runs at that target); false, with dispatch
///   unchanged, for a null pointer, an unknown name, a target this build
///   did not compile (CORVUS_DISABLED_TARGETS) or one this CPU cannot run.
///
/// The result of each function at the limited target is the result a build
/// capped to that target at compile time gives, bit for bit. A later call
/// replaces the limit; it does not narrow it further.
///
/// Not thread-safe: call it while no other thread is inside corvus, for
/// example once at startup or between batches. The limit is process-wide and
/// goes through Highway's own target mask, so it also limits any other code
/// in the process that dispatches through the same Highway library. Within
/// corvus only clear_target_limit() ends it; code that calls Highway
/// directly can too (docs/USER-GUIDE.md, section 9).
[[nodiscard]] bool limit_target(const char* name) noexcept;

/// \brief Removes a limit set by limit_target(); dispatch returns to the
///   best compiled target this CPU can run.
///
/// Same thread-safety contract as limit_target(). It also clears any target
/// mask another caller set through Highway's DisableTargets.
void clear_target_limit() noexcept;

/// \brief out[i] = erf(in[i]).
///
/// <!-- claim: erf --> Max 1 ULP over the full domain on validated tiers. Specials: erf(+/-0)
/// = +/-0, erf(+/-inf) = +/-1, NaN propagates (payload preserved).
void erf(std::span<const double> in, std::span<double> out) noexcept;

/// \brief erf(x) for one point; the scalar entry point of erf.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double erf(double x) noexcept;

/// \brief out[i] = erfc(in[i]).
///
/// Accuracy on validated tiers: <!-- claim: erfc.core erfc.subnormal --> max 1 ULP for |x| <= 6 and for subnormal
/// results; <!-- claim: erfc.tail --> max 2 ULP for normal-result x > 6 (the contract; it
/// measures below that, see docs/ACCURACY.md). Specials: erfc(-inf) = 2,
/// erfc(+inf) = 0, results underflow gradually past x ~ 26.5, NaN
/// propagates (payload preserved).
void erfc(std::span<const double> in, std::span<double> out) noexcept;

/// \brief erfc(x) for one point; the scalar entry point of erfc.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double erfc(double x) noexcept;

/// \brief out[i] = log |Gamma(in[i])| (C's lgamma, SciPy's gammaln).
///
/// Defined on the whole real axis. No sign output: like SciPy's gammaln,
/// and unlike C's signgam, the sign of Gamma is not reported.
///
/// Accuracy on validated tiers: see docs/ACCURACY.md for the per-region
/// table. Relative accuracy holds on the positive axis, including
/// arbitrarily close to the zeros at x = 1 and x = 2, which are exact. On
/// the negative axis lgamma also passes through zero wherever
/// |Gamma(x)| = 1 -- infinitely many points with no closed form -- and
/// near those the bound is absolute rather than relative; the measured
/// split is documented.
///
/// Specials: lgamma(1) = lgamma(2) = +0; +inf at every pole (x = 0 and the
/// negative integers), on overflow (x above ~2.5599833e305), and at both
/// infinities; NaN propagates (payload preserved).
void lgamma(std::span<const double> in, std::span<double> out) noexcept;

/// \brief lgamma(x) for one point; the scalar entry point of lgamma.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double lgamma(double x) noexcept;

/// \brief out[i] = erfinv(in[i]), the inverse error function.
///
/// Accuracy on validated tiers: see docs/ACCURACY.md. Specials:
/// erfinv(+/-0) = +/-0, erfinv(+/-1) = +/-inf, |in[i]| > 1 gives NaN, NaN
/// propagates (payload preserved).
void erfinv(std::span<const double> in, std::span<double> out) noexcept;

/// \brief erfinv(x) for one point; the scalar entry point of erfinv.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double erfinv(double x) noexcept;

/// \brief out[i] = erfcinv(in[i]), the inverse complementary error function.
///
/// Useful directly as the normal quantile: probit(p) = -sqrt(2)*erfcinv(2p).
/// Accuracy on validated tiers: see docs/ACCURACY.md. Specials:
/// erfcinv(0) = +inf, erfcinv(2) = -inf, in[i] outside [0, 2] gives NaN, NaN
/// propagates (payload preserved).
void erfcinv(std::span<const double> in, std::span<double> out) noexcept;

/// \brief erfcinv(x) for one point; the scalar entry point of erfcinv.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double erfcinv(double x) noexcept;

/// \brief out[i] = P(a[i], x[i]), the regularized lower incomplete gamma
///   function (SciPy's `gammainc`).
///
/// P(a, x) = 1/Gamma(a) * integral from 0 to x of t^(a-1) e^-t dt, i.e. the
/// CDF of a Gamma(a, 1) variate. "Regularized" is the division by Gamma(a):
/// P is in [0, 1] and P + Q = 1.
///
/// Three spans, all the same length: `a`, `x` and `out`. Whichever of the
/// pair is the smaller at a given (a, x) is the one computed directly, so
/// the accuracy bound is relative on that side however far it underflows.
/// The other side is the complement of the direct side's double-double,
/// taken before any rounding; it is not always large (Q ~ 0.13 occurs) and
/// keeps the same per-region bound. See docs/ACCURACY.md for the measured
/// per-region table.
///
/// Specials: P(a, 0) = +0 and P(+inf, x) = +0 for finite a, x; P(0, x) = 1
/// and P(a, +inf) = 1 for finite a, x; P(0, 0), P(+inf, +inf) and any
/// negative a or x give NaN; NaN propagates (payload preserved).
void gamma_p(std::span<const double> a, std::span<const double> x,
             std::span<double> out) noexcept;

/// \brief P(a, x) for one point; the scalar entry point of gamma_p.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double gamma_p(double a, double x) noexcept;

/// \brief out[i] = Q(a[i], x[i]) = 1 - P(a[i], x[i]), the regularized upper
///   incomplete gamma function (SciPy's `gammaincc`).
///
/// Q(a, x) = 1/Gamma(a) * integral from x to infinity of t^(a-1) e^-t dt --
/// the survival function of a Gamma(a, 1) variate. Same span contract and
/// same compute-the-smaller-side rule as gamma_p; results underflow
/// gradually and then to zero as x grows, and stay relatively accurate
/// throughout the representable range.
///
/// Specials: Q(a, 0) = 1 and Q(+inf, x) = 1 for finite a, x; Q(0, x) = +0
/// and Q(a, +inf) = +0 for finite a, x; Q(0, 0), Q(+inf, +inf) and any
/// negative a or x give NaN; NaN propagates (payload preserved).
void gamma_q(std::span<const double> a, std::span<const double> x,
             std::span<double> out) noexcept;

/// \brief Q(a, x) for one point; the scalar entry point of gamma_q.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double gamma_q(double a, double x) noexcept;

/// \brief out[i] = I_x(a, b), the regularized incomplete beta function
///   (SciPy's `betainc`).
///
/// I_x(a, b) = 1/B(a, b) * integral from 0 to x of t^(a-1) (1-t)^(b-1) dt,
/// i.e. the CDF of a Beta(a, b) variate. "Regularized" is the division by the
/// beta function B(a, b) = Gamma(a)Gamma(b)/Gamma(a+b): I is in [0, 1] and
/// beta_p + beta_q = 1.
///
/// Four spans, all the same length: `a`, `b`, `x` and `out`. Whichever of the
/// pair is the smaller at a given (a, b, x) is the one computed directly, so
/// the accuracy bound is relative on that side however far it underflows. The
/// other side is the complement of the direct side's double-double, taken
/// before any rounding; it can be as small as ~2^-11 (below that the kernel
/// computes it directly) and keeps the same per-region bound. See
/// docs/ACCURACY.md for the measured per-region table.
///
/// Specials, with `a` and `b` finite and positive unless stated: I_0(a, b) =
/// +0 and I_1(a, b) = 1; a = 0 or b = +inf puts all the mass at 0, so
/// I_x = 1 for x in (0, 1]; b = 0 or a = +inf puts all the mass at 1, so
/// I_x = +0 for x in [0, 1). A degenerate parameter meeting the boundary its
/// own mass sits on gives NaN (a = 0 at x = 0; b = +inf at x = 0; b = 0 at
/// x = 1; a = +inf at x = 1), as does any two-way degeneracy among
/// {a in {0, +inf}, b in {0, +inf}}. Negative a or b, and x outside [0, 1],
/// give NaN; NaN propagates (payload preserved).
void beta_p(std::span<const double> a, std::span<const double> b,
            std::span<const double> x, std::span<double> out) noexcept;

/// \brief I_x(a, b) for one point; the scalar entry point of beta_p.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double beta_p(double a, double b, double x) noexcept;

/// \brief out[i] = 1 - I_x(a, b) = I_{1-x}(b, a), the complementary
///   regularized incomplete beta function.
///
/// The survival function of a Beta(a, b) variate. Same span contract and the
/// same compute-the-smaller-side rule as beta_p, so results stay relatively
/// accurate as they underflow toward either end of the domain.
///
/// Specials are beta_p's with the two limits exchanged: Q_0(a, b) = 1,
/// Q_1(a, b) = +0; a = 0 or b = +inf gives +0 for x in (0, 1]; b = 0 or
/// a = +inf gives 1 for x in [0, 1). The NaN cases are identical to beta_p's.
void beta_q(std::span<const double> a, std::span<const double> b,
            std::span<const double> x, std::span<double> out) noexcept;

/// \brief 1 - I_x(a, b) for one point; the scalar entry point of beta_q.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double beta_q(double a, double b, double x) noexcept;

/// \brief out[i] = ln B(a[i], b[i]) = lgamma(a) + lgamma(b) - lgamma(a+b).
///
/// Positive-parameter domain: a > 0 and b > 0, finite; anything else
/// returns NaN. (SciPy's `betaln` accepts non-positive arguments through
/// |Gamma|; corvus deliberately does not -- no statistical consumer needs
/// them.) Computed through the same double-double lgamma-difference
/// machinery as beta_p/beta_q's prefactor, so the a+b cancellation that
/// costs a plain three-lgamma assembly its accuracy for large parameters
/// is removed analytically. Accuracy: <!-- claim: lbeta.relative --> max 1 ULP where |ln B| >= 1,
/// <!-- claim: lbeta.abs --> 2^-53 absolute in the band around ln B's zero curve through (1,1),
/// where the result itself is ill-conditioned; measured correctly rounded on
/// the lines a = 1 and b = 1 (docs/ACCURACY.md); documented as correctly
/// rounded through v1.0.x. Symmetric in (a, b); saturates to -inf
/// where the true ln B falls below the double range (both parameters
/// huge); NaN propagates as a quiet NaN (the input payload is not preserved).
void lbeta(std::span<const double> a, std::span<const double> b,
           std::span<double> out) noexcept;

/// \brief lbeta(a, b) for one point; the scalar entry point of lbeta.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double lbeta(double a, double b) noexcept;

/// \brief out[i] = psi(in[i]), the digamma function (SciPy's `digamma`).
///
/// psi(x) = d/dx log Gamma(x) = Gamma'(x)/Gamma(x), defined on the whole real
/// axis.
///
/// Accuracy on validated tiers: see docs/ACCURACY.md for the per-region
/// table. The bound is RELATIVE on the positive axis, including arbitrarily
/// close to the unique positive zero at x ~ 1.4616321, which the kernel
/// reproduces by construction. On the negative axis psi also has a zero
/// between every consecutive pair of poles -- infinitely many points with no
/// closed form -- so there the bound is relative where |psi| >= 1 and
/// <!-- claim: digamma.neg_abs --> ABSOLUTE, of order 2^-53, inside the bands around those zeros; the
/// measured split is documented.
///
/// Specials: psi(+0) = -inf and psi(-0) = +inf (signed-zero pole
/// convention); NaN at every negative-integer pole, which includes -inf and
/// every double <= -2^53 since all of those are integers; +inf at +inf;
/// arguments small enough that -1/x overflows give -+inf accordingly; NaN
/// propagates (payload preserved).
void digamma(std::span<const double> in, std::span<double> out) noexcept;

/// \brief digamma(x) for one point; the scalar entry point of digamma.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double digamma(double x) noexcept;

/// \brief out[i] = psi_1(in[i]), the trigamma function (SciPy's
///   `polygamma(1, .)`).
///
/// psi_1(x) = d/dx psi(x) = d^2/dx^2 log Gamma(x), defined on the whole real
/// axis.
///
/// Accuracy on validated tiers: see docs/ACCURACY.md for the per-region
/// table. The bound is RELATIVE EVERYWHERE, with no absolute band anywhere --
/// psi_1(x) = sum over n >= 0 of 1/(x + n)^2 is a sum of squares, hence
/// strictly positive wherever it is finite, so unlike digamma and lgamma this
/// function has no zeros for a relative metric to break down at. Its
/// negative-axis minimum is 8.933, at x ~ -0.4957.
///
/// Specials: every pole is a DOUBLE pole and therefore sign-unambiguous, so
/// the answer is +inf at both +0 and -0, at every negative-integer pole
/// (which includes -inf and every double <= -2^53, all of which are
/// integers), and at any argument small enough that 1/x^2 overflows --
/// subnormals of either sign included. psi_1(+inf) = +0; NaN propagates
/// (payload preserved).
void trigamma(std::span<const double> in, std::span<double> out) noexcept;

/// \brief trigamma(x) for one point; the scalar entry point of trigamma.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double trigamma(double x) noexcept;

/// \brief out[i] = x with P(a[i], x) = p[i], the inverse of the regularized
///   lower incomplete gamma function in its second argument (SciPy's
///   `gammaincinv`).
///
/// Equivalently the quantile function of a Gamma(a, 1) variate. Three spans,
/// all the same length: `a`, `p` and `out`.
///
/// Whichever of p and 1 - p is <= 1/2 is the one solved against, the switch
/// being exact, so the accuracy bound is relative on both sides of the
/// median and down to subnormal answers. See docs/ACCURACY.md for the
/// measured per-regime table. Note that for a above ~3e34 one ulp of x
/// already carries P from saturated-0 to saturated-1, so the answer is a or
/// one of its neighbours for every p in (0, 1) that is not a hard limit;
/// above ~5e35 the whole transition fits inside half an ulp and the answer
/// is x = a exactly. Either way it is the correctly rounded result (within
/// the 1-ULP bound), not a shortcut.
///
/// Specials: p = 0 gives +0 and p = 1 gives +inf; p outside [0, 1] gives
/// NaN, as do a <= 0 and a = +inf; NaN propagates (payload preserved).
void gamma_p_inv(std::span<const double> a, std::span<const double> p,
                 std::span<double> out) noexcept;

/// \brief x with P(a, x) = p for one point; the scalar entry point of
///   gamma_p_inv.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double gamma_p_inv(double a, double p) noexcept;

/// \brief out[i] = x with Q(a[i], x) = q[i], the inverse of the regularized
///   upper incomplete gamma function in its second argument (SciPy's
///   `gammainccinv`).
///
/// The survival-function quantile of a Gamma(a, 1) variate. Same span
/// contract, same exact side switch and the same accuracy statement as
/// gamma_p_inv -- the two are one kernel with one bit of orientation. A q of
/// 1e-300 is solved to that accuracy, although the matching p, 1 - 1e-300,
/// cannot be represented as a double.
///
/// Specials: q = 0 gives +inf and q = 1 gives +0; q outside [0, 1] gives
/// NaN, as do a <= 0 and a = +inf; NaN propagates (payload preserved).
void gamma_q_inv(std::span<const double> a, std::span<const double> q,
                 std::span<double> out) noexcept;

/// \brief x with Q(a, x) = q for one point; the scalar entry point of
///   gamma_q_inv.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double gamma_q_inv(double a, double q) noexcept;

/// \brief out[i] = x with I_x(a[i], b[i]) = p[i], the inverse of the
///   regularized incomplete beta function in its third argument (SciPy's
///   `betaincinv`).
///
/// Equivalently the quantile function of a Beta(a, b) variate. Four spans, all
/// the same length: `a`, `b`, `p` and `out`.
///
/// Whichever of p and 1 - p is <= 1/2 is the one solved against, the switch
/// being exact, and the kernel then solves for whichever end of [0, 1] the
/// answer approaches -- so the accuracy bound is relative on both sides of the
/// median and down to subnormal answers. See docs/ACCURACY.md for the measured
/// per-regime table.
///
/// THE SWAP IDENTITY IS THE LOSSLESS ROUTE FOR AN ANSWER NEAR 1. A double
/// cannot hold 1 - 1e-30 to better than 1e-16 absolute, so an x near the top
/// of the range is resolution-limited no matter how it is computed. The
/// identity I_x(a, b) = 1 - I_{1-x}(b, a) turns that into a question with a
/// representable answer: `1 - x` AT FULL RELATIVE PRECISION is
/// `beta_p_inv(b, a, q)` (equivalently `beta_q_inv(b, a, p)`), because the two
/// calls solve the SAME equation with the parameters and the probability side
/// exchanged. Callers who need the distance from 1 rather than x itself should
/// use that form; it is exactly what the kernel does internally.
///
/// Two named regimes carry a weaker guarantee, both by the nature of the
/// problem rather than by the method. Where the inversion's condition number
/// kappa = sigma / (x f(x)) exceeds 2^18 (sigma the smaller of p and 1 - p, f
/// the Beta density), a double-double forward cannot pin x to 1 ULP: its own
/// ~2^-70 relative error, multiplied by kappa, already exceeds an ulp of x.
/// There the returned x satisfies a BACKWARD-error contract instead: its true
/// forward value is within 1 ulp of the requested probability. The regime
/// always contains pairs with BOTH a and b below ~1e-16, whose interior
/// density is ~4 min(a, b); it also reaches some small pairs (shapes near
/// 1e-8) at interior targets. Where the effective sample size
/// nu = ab/(a+b) is huge (audited band nu >= ~1e31; full collapse for
/// nu >~ 1e35) the entire transition from I = 0 to I = 1 happens inside one
/// or two ulp of x, so every interior probability has effectively the same
/// answer; that is the correctly rounded result, not a shortcut.
///
/// Specials, with `a` and `b` finite and positive unless stated: p = 0 gives
/// +0 and p = 1 gives 1. a = 0 or b = +inf puts all the mass at 0, so every
/// quantile is +0; b = 0 or a = +inf puts all the mass at 1, so every quantile
/// is 1. Any two-way degeneracy among {a in {0, +inf}, b in {0, +inf}} gives
/// NaN, as do negative a or b and p outside [0, 1]; NaN propagates (payload
/// preserved).
void beta_p_inv(std::span<const double> a, std::span<const double> b,
                std::span<const double> p, std::span<double> out) noexcept;

/// \brief x with I_x(a, b) = p for one point; the scalar entry point of
///   beta_p_inv.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double beta_p_inv(double a, double b, double p) noexcept;

/// \brief out[i] = x with 1 - I_x(a[i], b[i]) = q[i], the inverse of the
///   complementary regularized incomplete beta function in its third argument.
///
/// The survival-function quantile of a Beta(a, b) variate. Same span contract,
/// same exact side switch and the same accuracy statement as beta_p_inv -- the
/// two are one kernel with one bit of orientation. A q of 1e-300 is solved to
/// that accuracy, although the matching p, 1 - 1e-300, cannot be represented
/// as a double. The swap identity documented on beta_p_inv applies here too:
/// `1 - x` at full relative precision is `beta_q_inv(b, a, p)`.
///
/// Specials: q = 0 gives 1 and q = 1 gives +0; the parameter degeneracies and
/// the NaN cases are identical to beta_p_inv's.
void beta_q_inv(std::span<const double> a, std::span<const double> b,
                std::span<const double> q, std::span<double> out) noexcept;

/// \brief x with 1 - I_x(a, b) = q for one point; the scalar entry point of
///   beta_q_inv.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double beta_q_inv(double a, double b, double q) noexcept;

/// \brief out[i] = I0(in[i]), the modified Bessel function of the first
///   kind, order 0 (SciPy's `iv(0, .)` / `i0`).
///
/// Method: a truncated power series in q = x^2/4 for |x| <= 8 (all terms
/// positive, well conditioned), and a Chebyshev fit in 1/x times
/// exp(|x|)/sqrt(2*pi*|x|) for |x| > 8. Accuracy: <!-- claim: bessel --> max 1 ULP over the full
/// real axis, measured and gate-pinned on every SIMD tier
/// (docs/ACCURACY.md).
///
/// Specials: I0(0) = 1; I0(+-inf) = +inf; NaN propagates (payload
/// preserved). I0 saturates to +inf for |x| above the last finite double
/// (~713.99, the exact boundary is documented in docs/ACCURACY.md).
void i0(std::span<const double> in, std::span<double> out) noexcept;

/// \brief i0(x) for one point; the scalar entry point of i0.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double i0(double x) noexcept;

/// \brief out[i] = I1(in[i]), the modified Bessel function of the first
///   kind, order 1 (SciPy's `iv(1, .)` / `i1`).
///
/// Same method as i0, on the ODD series/fit pair: I1 is odd, so the sign of
/// a nonzero result matches the sign of the input. Accuracy: <!-- claim: bessel --> max 1 ULP
/// over the full real axis, measured and gate-pinned on every SIMD tier
/// (docs/ACCURACY.md).
///
/// Specials: I1(+0) = +0, I1(-0) = -0; I1(+inf) = +inf, I1(-inf) = -inf; NaN
/// propagates (payload preserved). I1 saturates to +-inf for |x| above the
/// last finite double (~713.99, close to but not identical to i0's
/// boundary; see docs/ACCURACY.md).
void i1(std::span<const double> in, std::span<double> out) noexcept;

/// \brief i1(x) for one point; the scalar entry point of i1.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double i1(double x) noexcept;

/// \brief out[i] = exp(-|in[i]|) * I0(in[i]), the exponentially-scaled
///   modified Bessel function of the first kind, order 0 (SciPy's
///   `ive(0, .)`).
///
/// Useful wherever I0 itself would overflow (I0 overflows past |x| ~ 714):
/// this stays finite over the whole real axis. A(kappa) = i1e(kappa) /
/// i0e(kappa) is the exact mean resultant length of a von Mises(kappa)
/// distribution, computed without ever forming the unscaled I0/I1.
/// Accuracy: <!-- claim: bessel --> max 1 ULP over the full real axis, measured and gate-pinned
/// on every SIMD tier (docs/ACCURACY.md).
///
/// Specials: i0e(0) = 1; i0e(+-inf) = +0; NaN propagates (payload
/// preserved). Never underflows on a finite double (minimum ~3e-155 at
/// DBL_MAX).
void i0e(std::span<const double> in, std::span<double> out) noexcept;

/// \brief i0e(x) for one point; the scalar entry point of i0e.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double i0e(double x) noexcept;

/// \brief out[i] = sign(in[i]) * exp(-|in[i]|) * I1(|in[i]|), the
///   exponentially-scaled modified Bessel function of the first kind,
///   order 1 (SciPy's `ive(1, .)`).
///
/// Same scaling rationale as i0e, on the odd pair; see i0e's doc for the von
/// Mises mean-resultant-length identity. Accuracy: <!-- claim: bessel --> max 1 ULP over the full
/// real axis, measured and gate-pinned on every SIMD tier
/// (docs/ACCURACY.md).
///
/// Specials: i1e(+0) = +0, i1e(-0) = -0; i1e(+inf) = +0, i1e(-inf) = -0
/// (sign follows the input at both zero and infinity); NaN propagates
/// (payload preserved).
void i1e(std::span<const double> in, std::span<double> out) noexcept;

/// \brief i1e(x) for one point; the scalar entry point of i1e.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double i1e(double x) noexcept;

/// \brief out[i] = exp(in[i]).
///
/// Assembled from corvus's internal double-double exp core (audited at
/// 2^-68.4 relative before the final rounding), so the result is the
/// <!-- claim: exp.normal --> correctly rounded exp except within ~2^-15 ulp of a rounding tie.
/// Subnormal results take ONE extra rounding through the two-step
/// power-of-two scaling (worst construction bound ~0.75 ulp of the
/// output, within the <!-- claim: exp.subnormal --> 1-ULP gate). Accuracy: measured and gate-pinned
/// per SIMD tier
/// (docs/ACCURACY.md). Overflow to +inf and gradual underflow through the
/// subnormals to 0 cross at the correctly rounded thresholds.
///
/// Specials: exp(+-0) = 1 exactly; exp(-inf) = +0; exp(+inf) = +inf; NaN
/// propagates (payload preserved).
void exp(std::span<const double> in, std::span<double> out) noexcept;

/// \brief exp(x) for one point; the scalar entry point of exp.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double exp(double x) noexcept;

/// \brief out[i] = exp(in[i]) - 1 without the cancellation of forming
///   exp(x) first.
///
/// Below |x| = 2^-6 a double-double series; above it the internal
/// double-double exp core with the 1 subtracted before any rounding. The
/// result is the <!-- claim: expm1 --> correctly rounded expm1 except within ~2^-11 ulp of a
/// rounding tie (the core's error is amplified up to ~65x just above the
/// series cut). Accuracy: measured and gate-pinned per SIMD tier
/// (docs/ACCURACY.md). Overflow to +inf crosses at the correctly rounded
/// threshold, and expm1(x) = -1 exactly for x <= -38.
///
/// Specials, as std::expm1: expm1(+-0) = +-0 with the sign preserved;
/// expm1(-inf) = -1; expm1(+inf) = +inf; NaN propagates (payload
/// preserved).
void expm1(std::span<const double> in, std::span<double> out) noexcept;

/// \brief expm1(x) for one point; the scalar entry point of expm1.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double expm1(double x) noexcept;

/// \brief out[i] = log(in[i]), natural logarithm.
///
/// Assembled from corvus's internal double-double log core (audited at
/// 2^-67.88 relative, centred-mantissa table so full relative accuracy holds
/// through x near 1), then rounded once. Subnormal inputs are prescaled
/// exactly on every tier. Accuracy: measured and gate-pinned per SIMD
/// tier (docs/ACCURACY.md).
///
/// Specials: log(+-0) = -inf; log(x < 0) = NaN; log(1) = +0 exactly;
/// log(+inf) = +inf; NaN propagates (payload preserved).
void log(std::span<const double> in, std::span<double> out) noexcept;

/// \brief log(x) for one point; the scalar entry point of log.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double log(double x) noexcept;

/// \brief out[i] = log(1 + in[i]) without the cancellation of forming
///   1 + x first.
///
/// 1 + x is captured exactly (TwoSum) and handed to the same core as
/// `log`; below |x| = 2^-30 a dedicated series branch sidesteps the
/// core's seam rounding. Relative accuracy therefore holds for
/// tiny x (where log1p(x) ~ x) and
/// through the deep-cancellation corner near x = -1. Accuracy: measured
/// and gate-pinned per SIMD tier (docs/ACCURACY.md).
///
/// Specials: log1p(-1) = -inf; log1p(x < -1) = NaN; log1p(+-0) = +-0 with
/// the sign preserved; log1p(+inf) = +inf; NaN propagates (payload
/// preserved).
void log1p(std::span<const double> in, std::span<double> out) noexcept;

/// \brief log1p(x) for one point; the scalar entry point of log1p.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double log1p(double x) noexcept;

/// \brief out[i] = log1p(in[i]) - in[i], relative-accurate everywhere,
///   including near 0 where the two terms cancel.
///
/// For |x| <= 1/16 a double-double series for x^2 * T(x); above it the
/// double-double difference with 1 + x captured exactly, which keeps full
/// accuracy through the approach to x = -1. Below |x| = 2^-480 the result
/// -x^2/2 is formed exactly and rounded once onto the subnormal grid.
/// <!-- claim: log1pmx --> Correctly rounded except within ~2^-15 ulp of a rounding tie.
/// Accuracy: measured and gate-pinned per SIMD tier (docs/ACCURACY.md).
/// The function is <= 0 everywhere; large x gives ~ -x, finite.
///
/// Specials: log1pmx(+-0) = +0; log1pmx(-1) = -inf; log1pmx(x < -1) = NaN;
/// log1pmx(+inf) = -inf; NaN propagates (payload preserved).
void log1pmx(std::span<const double> in, std::span<double> out) noexcept;

/// \brief log1pmx(x) for one point; the scalar entry point of log1pmx.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double log1pmx(double x) noexcept;

/// \brief out[i] = cos(in[i]), over the FULL double range.
///
/// Quadrant reduction with an exact 4-part pi/2 split for |x| <= 2^23 and a
/// Payne-Hanek reduction beyond it (certified at each exponent's worst
/// reduction cancellation, including binary64's global worst case) -- there
/// is no domain cutoff and no libm fallback on any tier. Accuracy: measured
/// and gate-pinned per SIMD tier (docs/ACCURACY.md).
///
/// Specials: cos(+-0) = 1 exactly; cos(+-inf) = NaN; NaN propagates
/// (payload preserved), evaluated in-vector in every lane position.
void cos(std::span<const double> in, std::span<double> out) noexcept;

/// \brief cos(x) for one point; the scalar entry point of cos.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double cos(double x) noexcept;

/// \brief out[i] = sin(in[i]), over the FULL double range.
///
/// Same reduction and cores as cos (sin is computed from its own quadrant
/// table, not as cos(x - pi/2)). sin is odd by construction: sin(-x) is the
/// exact negation of sin(x) in every lane. Accuracy: measured and
/// gate-pinned per SIMD tier (docs/ACCURACY.md).
///
/// Specials: sin(+-0) = +-0 with the sign preserved exactly;
/// sin(+-inf) = NaN; NaN propagates (payload preserved), evaluated
/// in-vector in every lane position.
void sin(std::span<const double> in, std::span<double> out) noexcept;

/// \brief sin(x) for one point; the scalar entry point of sin.
///
/// Same bits as the span form on a length-1 span; see the file header.
[[nodiscard]] double sin(double x) noexcept;

}  // namespace corvus

#endif  // CORVUS_CORVUS_H_
