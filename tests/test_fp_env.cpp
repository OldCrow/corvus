// #137: every public entry point returns the same bits with flush-to-zero
// and denormals-are-zero on as with them off, and gives the caller's flush
// bits back.
//
// Inputs are the classes #132's DAZ/FTZ sweep found wrong without the
// guard: subnormal arguments, tiny normal arguments whose kernels scale
// through the subnormal range (erf below 2^-967), and beta inverses at
// extreme shapes. Every function runs as a span and through its scalar
// entry point. The test first shows that the mode is really on (DBL_MIN/2
// flushes to 0), so it cannot pass on a platform where setting it failed.
// Exits 77 (skipped) where src/fp_env.h has no register access.
#include <cfloat>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <span>
#include <vector>

#include "corvus/corvus.h"
#include "expect_target.h"
#include "src/fp_env.h"

namespace {
using corvus::detail::ReadFpControl;
using corvus::detail::WriteFpControl;
using S = std::span<const double>;
using O = std::span<double>;

#if defined(CORVUS_FP_ENV_X86)
constexpr uint64_t kSet = 0x8040;  // FTZ | DAZ
#elif defined(CORVUS_FP_ENV_AARCH64)
constexpr uint64_t kSet = uint64_t{1} << 24;  // FZ (AH, FIZ need FEAT_AFP)
#else
constexpr uint64_t kSet = 0;
#endif

uint64_t Bits(double d) {
  uint64_t u;
  std::memcpy(&u, &d, 8);
  return u;
}

struct Fn {
  const char* name;
  int arity;
  void (*v1)(S, O) noexcept;
  void (*v2)(S, S, O) noexcept;
  void (*v3)(S, S, S, O) noexcept;
  double (*s1)(double) noexcept;
  double (*s2)(double, double) noexcept;
  double (*s3)(double, double, double) noexcept;
};
#define F1(n) {#n, 1, corvus::n, nullptr, nullptr, corvus::n, nullptr, nullptr}
#define F2(n) {#n, 2, nullptr, corvus::n, nullptr, nullptr, corvus::n, nullptr}
#define F3(n) {#n, 3, nullptr, nullptr, corvus::n, nullptr, nullptr, corvus::n}
const Fn kFns[] = {
    F1(erf),         F1(erfc),        F1(lgamma), F1(erfinv),  F1(erfcinv),
    F1(digamma),     F1(trigamma),    F1(i0),     F1(i1),      F1(i0e),
    F1(i1e),         F1(exp),         F1(expm1),  F1(log),     F1(log1p),
    F1(log1pmx),     F1(cos),         F1(sin),    F2(gamma_p), F2(gamma_q),
    F2(gamma_p_inv), F2(gamma_q_inv), F2(lbeta),  F3(beta_p),  F3(beta_q),
    F3(beta_p_inv),  F3(beta_q_inv),
};

// Magnitudes around and below DBL_MIN, a few ordinary ones, and the far end.
const double kMag[] = {0.0,     0x1p-1074, 0x1p-1060, 0x1p-1030, 0x1p-1023,
                       DBL_MIN, 0x1p-1000, 0x1p-980,  0x1p-970,  0x1p-960,
                       1e-300,  1e-20,     0.25,      0.5,       1.0,
                       2.5,     30.0,      700.0,     1e300,     DBL_MAX};
// Probabilities and x in (0, 1), tiny ones included.
const double kUnit[] = {0x1p-1074,
                        0x1p-1040,
                        DBL_MIN,
                        1e-300,
                        1e-10,
                        0.25,
                        0x1.fffffffffffffp-2,
                        0.5,
                        0x1.0000000000001p-1,
                        0.75,
                        0.999};

struct Rows {
  std::vector<double> a, b, c;
};

Rows Inputs(int arity) {
  Rows r;
  if (arity == 1) {
    for (double m : kMag) r.a.push_back(m), r.a.push_back(-m);
    for (double u : kUnit) r.a.push_back(u), r.a.push_back(2.0 - u);
  } else if (arity == 2) {
    for (double x : kMag)
      for (double y : kMag) r.a.push_back(x), r.b.push_back(y);
    for (double x : kMag)
      for (double p : kUnit) r.a.push_back(x), r.b.push_back(p);
  } else {
    for (double x : kMag)
      for (double y : kMag)
        for (double p : kUnit)
          r.a.push_back(x), r.b.push_back(y), r.c.push_back(p);
  }
  return r;
}

void Run(const Fn& f, const Rows& r, std::vector<double>& span_out,
         std::vector<double>& scalar_out) {
  const size_t n = r.a.size();
  span_out.assign(n, 0.0);
  scalar_out.assign(n, 0.0);
  if (f.arity == 1) {
    f.v1(r.a, span_out);
    for (size_t i = 0; i < n; ++i) scalar_out[i] = f.s1(r.a[i]);
  } else if (f.arity == 2) {
    f.v2(r.a, r.b, span_out);
    for (size_t i = 0; i < n; ++i) scalar_out[i] = f.s2(r.a[i], r.b[i]);
  } else {
    f.v3(r.a, r.b, r.c, span_out);
    for (size_t i = 0; i < n; ++i) scalar_out[i] = f.s3(r.a[i], r.b[i], r.c[i]);
  }
}

bool FlushIsOn() {
  volatile double tiny = DBL_MIN;
  volatile double half = 0.5;
  return tiny * half == 0.0;
}
}  // namespace

int main() {
  if (!corvus_test::ReportAndCheckTarget()) return 2;
  if constexpr (kSet == 0) {
    std::printf("fp_env: no flush-mode register access here; skipped\n");
    return 77;
  }
  const uint64_t base = ReadFpControl();
  if ((base & corvus::detail::kFlushBits) != 0) {
    std::printf("FAIL: flush bits already set at start (0x%llx)\n",
                (unsigned long long)base);
    return 1;
  }
  int fails = 0;
  size_t rows = 0;
  for (const Fn& f : kFns) {
    const Rows r = Inputs(f.arity);
    std::vector<double> ref_span, ref_scalar, got_span, got_scalar;
    Run(f, r, ref_span, ref_scalar);

    WriteFpControl(base | kSet);
    if (!FlushIsOn()) {
      WriteFpControl(base);
      std::printf("FAIL: setting the flush bits did not flush\n");
      return 1;
    }
    Run(f, r, got_span, got_scalar);
    const uint64_t after = ReadFpControl();
    WriteFpControl(base);

    if ((after & corvus::detail::kFlushBits) != kSet) {
      std::printf("FAIL %s: flush bits after the calls 0x%llx, want 0x%llx\n",
                  f.name,
                  (unsigned long long)(after & corvus::detail::kFlushBits),
                  (unsigned long long)kSet);
      ++fails;
    }
    int shown = 0;
    for (size_t i = 0; i < r.a.size(); ++i) {
      for (int path = 0; path < 2; ++path) {
        const double want = path ? ref_scalar[i] : ref_span[i];
        const double got = path ? got_scalar[i] : got_span[i];
        if (Bits(got) == Bits(want)) continue;
        ++fails;
        if (shown++ < 3)
          std::printf("FAIL %s %s (%a, %a, %a): %a under flush, %a without\n",
                      f.name, path ? "scalar" : "span", r.a[i],
                      f.arity > 1 ? r.b[i] : 0.0, f.arity > 2 ? r.c[i] : 0.0,
                      got, want);
      }
    }
    rows += r.a.size();
  }
  std::printf("fp_env: 27 functions, %zu rows, span and scalar: %d failures\n",
              rows, fails);
  return fails ? 1 : 0;
}
