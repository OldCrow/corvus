#include "corvus/corvus.h"
#include "src/fp_env.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/log.cpp"
#include "hwy/foreach_target.h"

#include "src/driver-inl.h"
#include "src/log-inl.h"
#include "src/ops-inl.h"

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {

static HWY_NOINLINE void LogImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return LogVec(d, x); }, in, out);
}

static HWY_NOINLINE void Log1pImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return Log1pVec(d, x); }, in, out);
}

static HWY_NOINLINE void Log1pmxImpl(const double* pin, double* pout,
                                     size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return Log1pmxVec(d, x); }, in, out);
}

// Scalar entry points (#110): the span-of-one path, without the span.
static HWY_NOINLINE double LogScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return LogVec(d, x); }, v);
}

static HWY_NOINLINE double Log1pScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return Log1pVec(d, x); }, v);
}

static HWY_NOINLINE double Log1pmxScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return Log1pmxVec(d, x); }, v);
}

}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace corvus {

HWY_EXPORT(LogImpl);
HWY_EXPORT(Log1pImpl);
HWY_EXPORT(Log1pmxImpl);

// The dispatch calls stay INSIDE namespace corvus: with a single compiled
// target (the SSE2 cap) Highway collapses HWY_DYNAMIC_DISPATCH to
// N_SSE2::FUNC, and a globally qualified call would then name a namespace
// that does not exist. It compiles at every other tier, so only the cap
// sweep catches it.
void log(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(LogImpl)(in.data(), out.data(), out.size());
}

void log1p(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(Log1pImpl)(in.data(), out.data(), out.size());
}

void log1pmx(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(Log1pmxImpl)(in.data(), out.data(), out.size());
}

HWY_EXPORT(LogScalarImpl);
HWY_EXPORT(Log1pScalarImpl);
HWY_EXPORT(Log1pmxScalarImpl);

double log(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(LogScalarImpl)(detail::Fence(x)));
}

double log1p(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(Log1pScalarImpl)(detail::Fence(x)));
}

double log1pmx(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(
      HWY_DYNAMIC_DISPATCH(Log1pmxScalarImpl)(detail::Fence(x)));
}

}  // namespace corvus
#endif  // HWY_ONCE
