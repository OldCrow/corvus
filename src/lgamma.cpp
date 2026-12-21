#include "corvus/corvus.h"
#include "src/fp_env.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/lgamma.cpp"
#include "hwy/foreach_target.h"

#include "src/driver-inl.h"
#include "src/lgamma-inl.h"
#include "src/ops-inl.h"

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {

static HWY_NOINLINE void LgammaImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return LgammaVec(d, x); }, in, out);
}

// Scalar entry points (#110): the span-of-one path, without the span.
static HWY_NOINLINE double LgammaScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return LgammaVec(d, x); }, v);
}

}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace corvus {

HWY_EXPORT(LgammaImpl);

// The dispatch calls stay INSIDE namespace corvus: with a single compiled
// target (the SSE2 cap) Highway collapses HWY_DYNAMIC_DISPATCH to
// N_SSE2::FUNC, and a globally qualified call would then name a namespace
// that does not exist. It compiles at every other tier, so only the cap
// sweep catches it.
void lgamma(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(LgammaImpl)(in.data(), out.data(), out.size());
}

HWY_EXPORT(LgammaScalarImpl);

double lgamma(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(
      HWY_DYNAMIC_DISPATCH(LgammaScalarImpl)(detail::Fence(x)));
}

}  // namespace corvus
#endif  // HWY_ONCE
