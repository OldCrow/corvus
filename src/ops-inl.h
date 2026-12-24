// SIMD op facade. Kernels use only corvus::HWY_NAMESPACE::ops — never hn::
// directly. To migrate to std::simd later, reimplement this file; kernels
// are untouched. Per-target include guard (Highway -inl.h idiom).

// Every kernel TU includes this file, so the fast-math tripwire (#78) lives
// here, outside the per-target guard.
#include "src/fp_guard.h"

#if defined(CORVUS_OPS_INL_H_) == defined(HWY_TARGET_TOGGLE)
#ifdef CORVUS_OPS_INL_H_
#undef CORVUS_OPS_INL_H_
#else
#define CORVUS_OPS_INL_H_
#endif

#include "hwy/highway.h"
// The Highway CMake chose, not another one earlier in the search order (#140,
// cmake/FindOrFetchHighway.cmake). Before the next include, so that a
// mismatched tree fails here first.
#if defined(CORVUS_HWY_EXPECTED) && \
    HWY_MAJOR * 1000000 + HWY_MINOR * 1000 + HWY_PATCH != CORVUS_HWY_EXPECTED
#error \
    "corvus: these Highway headers are not the ones CMake chose; another Highway is earlier in the include search order (CPATH, -I) -- see cmake/FindOrFetchHighway.cmake"
#endif
#include "hwy/contrib/math/math-inl.h"

// Outlining for HOT per-vector regions (#43). MSVC's codegen time is
// superlinear in function size, so under MSVC these stay HWY_NOINLINE like
// every other region core. Elsewhere a call per vector is a measurable tax
// on the short elementary kernels -- on NEON (2 lanes) the two outlined
// trig regions cost cos/sin 1.6x against the same algorithm inlined -- so
// clang and GCC inline them. Rare-path regions (behind an AllFalse skip)
// keep HWY_NOINLINE on every compiler: outlined, they stay out of the hot
// loop's register allocation. #ifndef-guarded: the per-target
// re-inclusion of this file defines it once.
#ifndef CORVUS_OUTLINE
#if defined(_MSC_VER) && !defined(__clang__)
#define CORVUS_OUTLINE HWY_NOINLINE
#else
#define CORVUS_OUTLINE HWY_INLINE
#endif
#endif

// Route census markers (#82 T7; src/route_census.h). CORVUS_ROUTE(d,
// "family/route", mask) records the route for lane 0 in a census build.
// CORVUS_ROUTE_SCOPE(d, region) opens a region block: a block that runs when
// ANY lane is in the region (padded lanes included) records routes only
// while lane 0 is in it. Both are empty otherwise. `op` is the ops alias
// every kernel header declares.
#ifndef CORVUS_ROUTE
#define CORVUS_ROUTE_CAT2(a, b) a##b
#define CORVUS_ROUTE_CAT(a, b) CORVUS_ROUTE_CAT2(a, b)
#if defined(CORVUS_ROUTE_CENSUS)
#include "src/route_census.h"
#define CORVUS_ROUTE(d, name, mask) \
  ::corvus::census::Hit(name, op::FirstLaneTrue(d, mask))
#define CORVUS_ROUTE_SCOPE(d, region)             \
  const ::corvus::census::Scope CORVUS_ROUTE_CAT( \
      corvus_route_scope_, __LINE__)(op::FirstLaneTrue(d, region))
#else
// sizeof: the mask is named, so it counts as used, but never evaluated.
#define CORVUS_ROUTE(d, name, mask) ((void)sizeof(mask))
#define CORVUS_ROUTE_SCOPE(d, region) ((void)sizeof(region))
#endif
#endif

// Floor census (#82 T4): in a census build the Dekker products take the
// caller's source location (a defaulted trailing parameter) and record
// `floor:<file>:<line>` when lane 0's product is nonzero and below the
// ProdLow floor, 2^-968. The dd products forward it, so a hit names the
// kernel's call site. Empty outside a census build.
#ifndef CORVUS_FLOOR_LOC
#if defined(CORVUS_ROUTE_CENSUS)
#include <source_location>
#define CORVUS_FLOOR_LOC \
  , const std::source_location& corvus_loc = std::source_location::current()
#define CORVUS_FLOOR_FWD , corvus_loc
#else
#define CORVUS_FLOOR_LOC
#define CORVUS_FLOOR_FWD
#endif
#endif

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {
namespace ops {

namespace hn = hwy::HWY_NAMESPACE;

template <typename T>
using ScalableTag = hn::ScalableTag<T>;
template <class D>
using SignedTag = hn::RebindToSigned<D>;
template <class D>
using V = hn::Vec<D>;
template <class D>
using M = hn::Mask<D>;

using hn::Lanes;
using hn::MaxLanes;  // compile-time lane bound (driver unroll choice)

template <class D>
HWY_INLINE V<D> Load(D d, const double* p) {
  return hn::LoadU(d, p);
}
// Zero-filled LoadN: no kernel or driver uses it (the driver builds its tail
// in registers, src/driver-inl.h). Kept for the component tests (test_exp_dd, test_dd_special,
// bench_lgamma_components and others), which drive internal dd cores with a
// masked tail of their own (#81 L-21).
template <class D>
HWY_INLINE V<D> LoadN(D d, const double* p, size_t n) {
  return hn::LoadN(d, p, n);
}
// Mask of the first n lanes (the driver's register-only tail load, v1.2.1).
template <class D>
HWY_INLINE M<D> FirstN(D d, size_t n) {
  return hn::FirstN(d, n);
}
template <class D>
HWY_INLINE void Store(V<D> v, D d, double* p) {
  hn::StoreU(v, d, p);
}
template <class D>
HWY_INLINE void StoreN(V<D> v, D d, double* p, size_t n) {
  hn::StoreN(v, d, p, n);
}

// Lane type of a tag: Set/BitCast are used with both the double tag and the
// SignedTag (exponent assembly in exp_dd), so they are not double-only.
template <class D>
using T = hn::TFromD<D>;

template <class D>
HWY_INLINE V<D> Set(D d, T<D> x) {
  return hn::Set(d, x);
}
// Lane 0 of a vector, for the scalar entry points (#42).
template <class V>
HWY_INLINE auto GetLane(V v) {
  return hn::GetLane(v);
}
template <class D>
HWY_INLINE V<D> Zero(D d) {
  return hn::Zero(d);
}

// Reinterpret lanes without converting: used to build 2^e from an integer
// exponent field. No-op at runtime.
template <class D, class VFrom>
HWY_INLINE V<D> BitCast(D d, VFrom v) {
  return hn::BitCast(d, v);
}

template <class V>
HWY_INLINE V Add(V a, V b) {
  return hn::Add(a, b);
}
template <class V>
HWY_INLINE V Sub(V a, V b) {
  return hn::Sub(a, b);
}
template <class V>
HWY_INLINE V Mul(V a, V b) {
  return hn::Mul(a, b);
}
template <class V>
HWY_INLINE V Div(V a, V b) {
  return hn::Div(a, b);
}
template <class V>
HWY_INLINE V MulAdd(V a, V b, V c) {
  return hn::MulAdd(a, b, c);
}
// No ops::MulSub (#10): the facade mirrors what kernels USE, and the one
// thing MulSub is tempting for -- exact residuals fma(a, b, -fl(a*b)) --
// is exactly what non-FMA emulation silently zeroes. Exact residuals go
// through the capability-guarded ProdLow/SquareLow below, which consume
// hn::MulSub internally only under HWY_NATIVE_FMA.
template <class V>
HWY_INLINE V Neg(V a) {
  return hn::Neg(a);
}

template <class V>
HWY_INLINE V Sqrt(V a) {
  return hn::Sqrt(a);
}
template <class V>
HWY_INLINE V Abs(V a) {
  return hn::Abs(a);
}
template <class V>
HWY_INLINE V Min(V a, V b) {
  return hn::Min(a, b);
}
template <class V>
HWY_INLINE V Max(V a, V b) {
  return hn::Max(a, b);
}
template <class V>
HWY_INLINE V CopySign(V magn, V sign) {
  return hn::CopySign(magn, sign);
}

template <class V>
HWY_INLINE auto Lt(V a, V b) {
  return hn::Lt(a, b);
}
template <class V>
HWY_INLINE auto Ge(V a, V b) {
  return hn::Ge(a, b);
}
template <class V>
HWY_INLINE auto Gt(V a, V b) {
  return hn::Gt(a, b);
}
template <class V>
HWY_INLINE auto Eq(V a, V b) {
  return hn::Eq(a, b);
}
template <class V>
HWY_INLINE auto IsNaN(V a) {
  return hn::IsNaN(a);
}

// Round to nearest integral value, ties to even (matches FRINTN/VROUNDPD).
template <class V>
HWY_INLINE V Round(V a) {
  return hn::Round(a);
}
// Truncating float->int conversion (exact when the input is integral).
template <class DI, class V>
HWY_INLINE hn::Vec<DI> ConvertToInt(DI di, V a) {
  return hn::ConvertTo(di, a);
}
template <int kBits, class V>
HWY_INLINE V ShiftLeft(V a) {
  return hn::ShiftLeft<kBits>(a);
}
// Arithmetic shift on signed lanes: floor division by 2^kBits, negatives
// included (relied on to split an exponent into table index and power of 2).
template <int kBits, class V>
HWY_INLINE V ShiftRight(V a) {
  return hn::ShiftRight<kBits>(a);
}
template <class V>
HWY_INLINE V And(V a, V b) {
  return hn::And(a, b);
}
template <class V>
HWY_INLINE V Or(V a, V b) {
  return hn::Or(a, b);
}
// Added for the trig kernels (#32): quadrant sign application and the
// bitmask core-select (Xor(a, And(m, Xor(a, b)))), on double and integer
// vectors alike.
template <class V>
HWY_INLINE V Xor(V a, V b) {
  return hn::Xor(a, b);
}
// Integer->double conversion (exact for the exponent-sized values corvus
// converts). The float->int direction is ConvertToInt above.
template <class D, class VI>
HWY_INLINE V<D> ConvertToDouble(D d, VI a) {
  return hn::ConvertTo(d, a);
}
// out[i] = base[index[i]]; index in units of lanes, not bytes.
template <class D, class VI>
HWY_INLINE V<D> GatherIndex(D d, const double* base, VI index) {
  return hn::GatherIndex(d, base, index);
}
template <class M, class V>
HWY_INLINE V IfThenElse(M m, V yes, V no) {
  return hn::IfThenElse(m, yes, no);
}
template <class D, class M>
HWY_INLINE bool AllFalse(D d, M m) {
  return hn::AllFalse(d, m);
}
template <class D, class M>
HWY_INLINE bool AllTrue(D d, M m) {
  return hn::AllTrue(d, m);
}
// Mask complement; the route census marks a region's other side with it.
template <class M>
HWY_INLINE M MaskNot(M m) {
  return hn::Not(m);
}
// Lane 0's bit of m: the route census reads the one row it evaluates there.
template <class D, class M>
HWY_INLINE bool FirstLaneTrue(D d, M m) {
  return hn::FindFirstTrue(d, m) == 0;
}

template <class D>
HWY_INLINE V<D> Exp(D d, V<D> x) {
  return hn::Exp(d, x);
}

// Low part of a*a given p = fl(a*a), i.e. the exact residual a^2 - p.
// With native FMA this is one MulSub; without it (SSE2/SSSE3/SSE4), the
// emulated mul-then-sub rounds a*a to exactly p and silently returns 0,
// so use Dekker's split (exact: a_hi has <= 26 significant bits, all
// partial products fit in a double).
#if defined(CORVUS_ROUTE_CENSUS)
// The floor census's test: lane 0's product a*b (rounded: p) is nonzero and
// below 2^-968, where the low part stops being exact (ProdLow, below).
template <class D>
HWY_INLINE void FloorCheck(D d, V<D> a, V<D> b, V<D> p,
                           const std::source_location& loc) {
  const auto z = hn::Zero(d);
  const auto nz = hn::And(hn::Not(hn::Eq(a, z)), hn::Not(hn::Eq(b, z)));
  const auto tiny = hn::And(nz, hn::Lt(hn::Abs(p), hn::Set(d, 0x1p-968)));
  ::corvus::census::Floor(loc.file_name(), loc.line(), FirstLaneTrue(d, tiny));
}
#endif

template <class D>
HWY_INLINE V<D> SquareLow(D d, V<D> a, V<D> p CORVUS_FLOOR_LOC) {
#if defined(CORVUS_ROUTE_CENSUS)
  FloorCheck(d, a, a, p, corvus_loc);
#endif
#if HWY_NATIVE_FMA
  (void)d;
  return hn::MulSub(a, a, p);
#else
  const auto split = hn::Set(d, 134217729.0);  // 2^27 + 1
  const auto t = hn::Mul(a, split);
  const auto a_hi = hn::Sub(t, hn::Sub(t, a));
  const auto a_lo = hn::Sub(a, a_hi);
  const auto e = hn::Sub(hn::Mul(a_hi, a_hi), p);
  const auto cross = hn::Mul(hn::Set(d, 2.0), hn::Mul(a_hi, a_lo));
  return hn::Add(hn::Add(e, cross), hn::Mul(a_lo, a_lo));
#endif
}

// Low part of a*b given p = fl(a*b), i.e. the exact residual a*b - p; the
// two-operand form of SquareLow, and subject to the same FMA hazard, so it
// carries the same capability guard. Dekker's product needs both operands
// split. Exact only between a CEILING and a FLOOR, for this and SquareLow:
//   * ceiling: |a|, |b| < 2^996, or the 2^27+1 split overflows;
//   * floor: |a*b| >~ 2^-968. Below it the residual is not representable
//     on the 2^-1074 grid: Dekker's partial products round on non-FMA tiers
//     (gross: #59 measured 2.2e7 ULP downstream), and even a fused MulSub
//     rounds the residual (mild: 1 ULP-class downstream).
// Every caller must sit between the two or prescale by an exact power of
// two (DdDivDd, LogDdAny, the beta/gamma 2^900 clamps).
template <class D>
HWY_INLINE V<D> ProdLow(D d, V<D> a, V<D> b, V<D> p CORVUS_FLOOR_LOC) {
#if defined(CORVUS_ROUTE_CENSUS)
  FloorCheck(d, a, b, p, corvus_loc);
#endif
#if HWY_NATIVE_FMA
  (void)d;
  return hn::MulSub(a, b, p);
#else
  const auto split = hn::Set(d, 134217729.0);  // 2^27 + 1
  const auto ta = hn::Mul(a, split);
  const auto a_hi = hn::Sub(ta, hn::Sub(ta, a));
  const auto a_lo = hn::Sub(a, a_hi);
  const auto tb = hn::Mul(b, split);
  const auto b_hi = hn::Sub(tb, hn::Sub(tb, b));
  const auto b_lo = hn::Sub(b, b_hi);
  auto e = hn::Sub(hn::Mul(a_hi, b_hi), p);
  e = hn::Add(e, hn::Mul(a_hi, b_lo));
  e = hn::Add(e, hn::Mul(a_lo, b_hi));
  return hn::Add(e, hn::Mul(a_lo, b_lo));
#endif
}

// Name of the target this TU is compiled for (#8): the one non-hn::
// backend call kernels need, so the std::simd swap claim stays literal --
// reimplement THIS file, nothing else.
HWY_INLINE const char* TargetName() { return hwy::TargetName(HWY_TARGET); }

}  // namespace ops
}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#endif  // include guard
