#include "corvus/corvus.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/beta.cpp"
#include "hwy/foreach_target.h"

#include "src/beta-inl.h"
#include "src/driver-inl.h"
#include "src/ops-inl.h"

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {

// One TU for both functions, per the AGENTS.md rule that the translation unit
// boundary is the SHARING boundary: beta_p and beta_q route onto the same four
// region cores, the same two prefactor paths and the same router, and differ
// only in the final handout -- splitting them would instantiate every core
// (and the R3 table's ten nested Clenshaw passes) twice per target for
// nothing. src/beta-inl.h includes src/gamma-inl.h for the gamma-limit
// slice's two template cores (GammaSeriesSum, GammaCfRecip); templates
// instantiate only what is called, so none of gamma's other cores land here.
static void BetaPImpl(const double* pa, const double* pb, const double* px,
                      double* pout, size_t n) {
  const std::span<const double> a(pa, n);
  const std::span<const double> b(pb, n);
  const std::span<const double> x(px, n);
  const std::span<double> out(pout, n);
  DriveTernary([](auto d, auto va, auto vb,
                  auto vx) { return BetaVec<true>(d, va, vb, vx); },
               a, b, x, out);
}

static void BetaQImpl(const double* pa, const double* pb, const double* px,
                      double* pout, size_t n) {
  const std::span<const double> a(pa, n);
  const std::span<const double> b(pb, n);
  const std::span<const double> x(px, n);
  const std::span<double> out(pout, n);
  DriveTernary([](auto d, auto va, auto vb,
                  auto vx) { return BetaVec<false>(d, va, vb, vx); },
               a, b, x, out);
}

// Third export in this TU per the same sharing rule: lbeta is the PA
// prefactor's own LgammaPosDd/LgammaDiffDd assembly re-handed (see
// LbetaVec's header in beta-inl.h) -- a separate TU would re-instantiate
// that machinery per target for nothing.
static void LbetaImpl(const double* pa, const double* pb, double* pout,
                      size_t n) {
  const std::span<const double> a(pa, n);
  const std::span<const double> b(pb, n);
  const std::span<double> out(pout, n);
  DriveBinary([](auto d, auto va, auto vb) { return LbetaVec(d, va, vb); }, a,
              b, out);
}

// Scalar entry points (#42): the same kernel on a broadcast point.
static double BetaPScalarImpl(double a, double b, double x) {
  return DriveScalarTernary(
      [](auto d, auto va, auto vb, auto vx) {
        return BetaVec<true>(d, va, vb, vx);
      },
      a, b, x);
}

static double BetaQScalarImpl(double a, double b, double x) {
  return DriveScalarTernary(
      [](auto d, auto va, auto vb, auto vx) {
        return BetaVec<false>(d, va, vb, vx);
      },
      a, b, x);
}

static double LbetaScalarImpl(double a, double b) {
  return DriveScalarBinary(
      [](auto d, auto va, auto vb) { return LbetaVec(d, va, vb); }, a, b);
}

}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace corvus {

HWY_EXPORT(BetaPImpl);
HWY_EXPORT(BetaQImpl);
HWY_EXPORT(LbetaImpl);

// The dispatch calls stay INSIDE namespace corvus: with a single compiled
// target (the SSE2 cap) Highway collapses HWY_DYNAMIC_DISPATCH to
// N_SSE2::FUNC, and a globally qualified call would then name a namespace that
// does not exist. It compiles at every other tier, so only the cap sweep
// catches it.
void beta_p(std::span<const double> a, std::span<const double> b,
            std::span<const double> x, std::span<double> out) noexcept {
  HWY_DASSERT(a.size() == out.size() && b.size() == out.size() &&
              x.size() == out.size());
  HWY_DYNAMIC_DISPATCH(BetaPImpl)(a.data(), b.data(), x.data(), out.data(),
                                  out.size());
}

void beta_q(std::span<const double> a, std::span<const double> b,
            std::span<const double> x, std::span<double> out) noexcept {
  HWY_DASSERT(a.size() == out.size() && b.size() == out.size() &&
              x.size() == out.size());
  HWY_DYNAMIC_DISPATCH(BetaQImpl)(a.data(), b.data(), x.data(), out.data(),
                                  out.size());
}

void lbeta(std::span<const double> a, std::span<const double> b,
           std::span<double> out) noexcept {
  HWY_DASSERT(a.size() == out.size() && b.size() == out.size());
  HWY_DYNAMIC_DISPATCH(LbetaImpl)(a.data(), b.data(), out.data(), out.size());
}

HWY_EXPORT(BetaPScalarImpl);
HWY_EXPORT(BetaQScalarImpl);
HWY_EXPORT(LbetaScalarImpl);

double beta_p(double a, double b, double x) noexcept {
  return HWY_DYNAMIC_DISPATCH(BetaPScalarImpl)(a, b, x);
}

double beta_q(double a, double b, double x) noexcept {
  return HWY_DYNAMIC_DISPATCH(BetaQScalarImpl)(a, b, x);
}

double lbeta(double a, double b) noexcept {
  return HWY_DYNAMIC_DISPATCH(LbetaScalarImpl)(a, b);
}

}  // namespace corvus
#endif  // HWY_ONCE
