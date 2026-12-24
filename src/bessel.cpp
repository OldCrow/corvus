#include "corvus/corvus.h"
#include "src/fp_env.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/bessel.cpp"
#include "hwy/foreach_target.h"

#include "src/bessel-inl.h"
#include "src/driver-inl.h"
#include "src/ops-inl.h"

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {

// ONE TU, FOUR EXPORTS, per the AGENTS.md rule that the translation unit
// boundary is the SHARING boundary: i0/i0e share BesselNu0's series and
// tail cores, i1/i1e share BesselNu1's -- splitting by export would
// instantiate each shared core twice per target for nothing. i0/i1 and
// i0e/i1e likewise share the exp_dd wrappers and the dd primitives.
// src/bessel-inl.h's file header and src/bessel_data.h document the
// evaluation scheme.

static HWY_NOINLINE void I0Impl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return BesselNu0(d, x).unscaled; }, in, out);
}

static HWY_NOINLINE void I0eImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return BesselNu0(d, x).scaled; }, in, out);
}

static HWY_NOINLINE void I1Impl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return BesselNu1(d, x).unscaled; }, in, out);
}

static HWY_NOINLINE void I1eImpl(const double* pin, double* pout, size_t n) {
  const std::span<const double> in(pin, n);
  const std::span<double> out(pout, n);
  DriveUnary([](auto d, auto x) { return BesselNu1(d, x).scaled; }, in, out);
}

// Scalar entry points (#110): the span-of-one path, without the span.
static HWY_NOINLINE double I0ScalarImpl(double v) {
  return DriveScalarUnary(
      [](auto d, auto x) { return BesselNu0(d, x).unscaled; }, v);
}

static HWY_NOINLINE double I0eScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return BesselNu0(d, x).scaled; },
                          v);
}

static HWY_NOINLINE double I1ScalarImpl(double v) {
  return DriveScalarUnary(
      [](auto d, auto x) { return BesselNu1(d, x).unscaled; }, v);
}

static HWY_NOINLINE double I1eScalarImpl(double v) {
  return DriveScalarUnary([](auto d, auto x) { return BesselNu1(d, x).scaled; },
                          v);
}

}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace corvus {

HWY_EXPORT(I0Impl);
HWY_EXPORT(I0eImpl);
HWY_EXPORT(I1Impl);
HWY_EXPORT(I1eImpl);

// The dispatch calls stay INSIDE namespace corvus: with a single compiled
// target (the SSE2 cap) Highway collapses HWY_DYNAMIC_DISPATCH to
// N_SSE2::FUNC, and a globally qualified call would then name a namespace
// that does not exist. It compiles at every other tier, so only the cap
// sweep catches it.
void i0(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(I0Impl)(in.data(), out.data(), out.size());
}

void i0e(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(I0eImpl)(in.data(), out.data(), out.size());
}

void i1(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(I1Impl)(in.data(), out.data(), out.size());
}

void i1e(std::span<const double> in, std::span<double> out) noexcept {
  HWY_DASSERT(in.size() == out.size());
  detail::FpEnvGuard guard;
  HWY_DYNAMIC_DISPATCH(I1eImpl)(in.data(), out.data(), out.size());
}

HWY_EXPORT(I0ScalarImpl);
HWY_EXPORT(I0eScalarImpl);
HWY_EXPORT(I1ScalarImpl);
HWY_EXPORT(I1eScalarImpl);

double i0(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(I0ScalarImpl)(detail::Fence(x)));
}

double i0e(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(I0eScalarImpl)(detail::Fence(x)));
}

double i1(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(I1ScalarImpl)(detail::Fence(x)));
}

double i1e(double x) noexcept {
  detail::FpEnvGuard guard;
  return detail::Fence(HWY_DYNAMIC_DISPATCH(I1eScalarImpl)(detail::Fence(x)));
}

}  // namespace corvus
#endif  // HWY_ONCE
