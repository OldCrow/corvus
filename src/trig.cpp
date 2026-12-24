#include "corvus/corvus.h"
#include "src/fp_env.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/trig.cpp"
#include "hwy/foreach_target.h"

#include "src/driver-inl.h"
#include "src/ops-inl.h"
#include "src/trig-inl.h"

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {

static HWY_NOINLINE void CosImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return CosVec(d, x); }, in, out);
}

static HWY_NOINLINE void SinImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return SinVec(d, x); }, in, out);
}

// Scalar entry points (#110): the span-of-one path, without the span.
static HWY_NOINLINE double CosScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return CosVec(d, x); }, v);
}

static HWY_NOINLINE double SinScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return SinVec(d, x); }, v);
}

}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace corvus {

HWY_EXPORT(CosImpl);
HWY_EXPORT(SinImpl);

// The dispatch calls stay INSIDE namespace corvus: with a single compiled
// target (the SSE2 cap) Highway collapses HWY_DYNAMIC_DISPATCH to
// N_SSE2::FUNC, and a globally qualified call would then name a namespace
// that does not exist. It compiles at every other tier, so only the cap
// sweep catches it.
void cos(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(CosImpl)(in.data(), out.data(), out.size());
}

void sin(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(SinImpl)(in.data(), out.data(), out.size());
}

HWY_EXPORT(CosScalarImpl);
HWY_EXPORT(SinScalarImpl);

double cos(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(CosScalarImpl)(detail::Fence(x)));
}

double sin(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(SinScalarImpl)(detail::Fence(x)));
}

}  // namespace corvus
#endif  // HWY_ONCE
