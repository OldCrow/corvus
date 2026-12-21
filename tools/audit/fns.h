// Shared scaffolding for the audit probes: the 27 public span functions and
// runtime tier selection (hwy::SetSupportedTargetsForTest, confirmed with
// corvus::active_target()).
#pragma once
#include <corvus/corvus.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <span>

#include "hwy/targets.h"

namespace audit {
using S = std::span<const double>;
using O = std::span<double>;
using U1 = void (*)(S, O) noexcept;
using U2 = void (*)(S, S, O) noexcept;
using U3 = void (*)(S, S, S, O) noexcept;
struct Fn {
  const char* name;
  int arity;
  U1 u1;
  U2 u2;
  U3 u3;
  double a, b, c;  // one benign in-domain point
};
#define AF1(n, x) {#n, 1, corvus::n, nullptr, nullptr, x, 0, 0}
#define AF2(n, x, y) {#n, 2, nullptr, corvus::n, nullptr, x, y, 0}
#define AF3(n, x, y, z) {#n, 3, nullptr, nullptr, corvus::n, x, y, z}
inline const Fn kFns[] = {
    AF1(erf, 0.7),
    AF1(erfc, 1.3),
    AF1(lgamma, 4.2),
    AF1(erfinv, 0.4),
    AF1(erfcinv, 0.3),
    AF1(digamma, 3.3),
    AF1(trigamma, 2.7),
    AF1(i0, 1.9),
    AF1(i1, 2.1),
    AF1(i0e, 5.5),
    AF1(i1e, 6.5),
    AF1(exp, 1.25),
    AF1(expm1, 0.3),
    AF1(log, 7.7),
    AF1(log1p, 0.2),
    AF1(log1pmx, 0.15),
    AF1(cos, 1.1),
    AF1(sin, 2.2),
    AF2(gamma_p, 2.5, 1.7),
    AF2(gamma_q, 3.5, 4.1),
    AF2(gamma_p_inv, 2.5, 0.3),
    AF2(gamma_q_inv, 3.5, 0.2),
    AF2(lbeta, 2.5, 3.5),
    AF3(beta_p, 2.0, 3.0, 0.4),
    AF3(beta_q, 2.5, 1.5, 0.6),
    AF3(beta_p_inv, 2.0, 3.0, 0.4),
    AF3(beta_q_inv, 2.5, 1.5, 0.6),
};
inline uint64_t Bits(double d) {
  uint64_t u;
  std::memcpy(&u, &d, 8);
  return u;
}
inline double FromBits(uint64_t u) {
  double d;
  std::memcpy(&d, &u, 8);
  return d;
}
inline void Call(const Fn& f, const double* a, const double* b, const double* c,
                 double* out, size_t n) {
  if (f.arity == 1)
    f.u1(S(a, n), O(out, n));
  else if (f.arity == 2)
    f.u2(S(a, n), S(b, n), O(out, n));
  else
    f.u3(S(a, n), S(b, n), S(c, n), O(out, n));
}
struct Tier {
  int64_t bit;
  const char* name;
};
inline const Tier kTiers[] = {
    {HWY_AVX3_ZEN4, "AVX3_ZEN4"}, {HWY_AVX3_DL, "AVX3_DL"},
    {HWY_AVX3, "AVX3"},           {HWY_AVX2, "AVX2"},
    {HWY_SSE4, "SSE4"},           {HWY_SSSE3, "SSSE3"},
    {HWY_SSE2, "SSE2"},
};
// Returns true when the tier is active after selection.
inline bool SelectTier(const Tier& t) {
  hwy::SetSupportedTargetsForTest(t.bit);
  return std::strcmp(corvus::active_target(), t.name) == 0;
}
}  // namespace audit
