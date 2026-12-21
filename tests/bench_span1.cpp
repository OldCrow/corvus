// Benchmark: the cost of ONE value through the span API, in the two shapes a
// caller can give it. Manual, quiet machine, Release only; not registered
// with ctest.
//
//   array:  the value and its result live in arrays (bench_erfinv's scalar
//           walk): out[i] = f(in[i]) through spans of length 1.
//   local:  the value arrives by value and the result is returned, as a
//           scalar wrapper in a consumer does it:
//             double f1(double x) { double r; f({&x, 1}, {&r, 1}); return r; }
//           The span then points at a stack slot written just before the
//           call, and the result is read back just after it.
//
//   scalar: the scalar entry point, double f(double) (v1.3.0, #110).
//
// The drivers' length-1 fast path (v1.2.1, #110) exists for the second shape.
//
// CORVUS_BENCH_FTZ=1 runs everything with flush-to-zero and
// denormals-are-zero on, to time the entry guard's restore path (#137).
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <span>
#include <vector>

#include "corvus/corvus.h"
#include "expect_target.h"

#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
#endif

namespace {

using Clock = std::chrono::steady_clock;
using Fn = void (*)(std::span<const double>, std::span<double>) noexcept;
using Sc = double (*)(double) noexcept;
volatile double g_sink;

#if defined(_MSC_VER)
#define BENCH_NOINLINE __declspec(noinline)
#else
#define BENCH_NOINLINE __attribute__((noinline))
#endif

BENCH_NOINLINE double Local(Fn f, double x) {
  double r;
  f(std::span<const double>(&x, 1), std::span<double>(&r, 1));
  return r;
}

template <class Body>
double Median(Body&& body, size_t n) {
  constexpr int kReps = 41;
  std::vector<double> t(kReps);
  body();
  for (auto& ti : t) {
    const auto t0 = Clock::now();
    body();
    const auto t1 = Clock::now();
    ti = std::chrono::duration<double, std::nano>(t1 - t0).count() /
         static_cast<double>(n);
  }
  std::nth_element(t.begin(), t.begin() + kReps / 2, t.end());
  return t[kReps / 2];
}

// Turns flush-to-zero and denormals-are-zero on for this thread. Returns
// false where this bench does not know the register.
bool SetFlush() {
#if defined(__x86_64__) || defined(_M_X64)
  _mm_setcsr(_mm_getcsr() | 0x8040u);
  return true;
#elif defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
  uint64_t v;
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(v));
  v |= uint64_t{1} << 24;
  __asm__ __volatile__("msr fpcr, %0" : : "r"(v) : "memory");
  return true;
#else
  return false;
#endif
}

void Run(const char* label, Fn f, Sc s, double lo, double hi) {
  constexpr size_t kN = 4096;
  std::mt19937_64 rng(4096);
  std::uniform_real_distribution<double> u(lo, hi);
  std::vector<double> in(kN), out(kN);
  for (auto& v : in) v = u(rng);

  const double batch = Median(
      [&] {
        f(in, out);
        g_sink = out[kN / 2];
      },
      kN);
  const double array = Median(
      [&] {
        for (size_t i = 0; i < kN; ++i)
          f(std::span<const double>(&in[i], 1), std::span<double>(&out[i], 1));
        g_sink = out[kN / 2];
      },
      kN);
  const double local = Median(
      [&] {
        double acc = 0.0;
        for (size_t i = 0; i < kN; ++i) acc += Local(f, in[i]);
        g_sink = acc;
      },
      kN);
  const double scalar = Median(
      [&] {
        double acc = 0.0;
        for (size_t i = 0; i < kN; ++i) acc += s(in[i]);
        g_sink = acc;
      },
      kN);
  std::printf("%-28s %9.1f %9.1f %9.1f %9.1f\n", label, batch, array, local,
              scalar);
}

// A short span built where it is used: the caller writes n values into a
// small array, calls, and reads the n results back. This is the shape that
// meets the tail for n below the lane count.
BENCH_NOINLINE double LocalN(Fn f, const double* src, size_t n) {
  double a[8], r[8];
  for (size_t k = 0; k < n; ++k) a[k] = src[k];
  f(std::span<const double>(a, n), std::span<double>(r, n));
  double sum = 0.0;
  for (size_t k = 0; k < n; ++k) sum += r[k];
  return sum;
}

void RunShort(const char* label, Fn f, double lo, double hi) {
  constexpr size_t kN = 4096;
  std::mt19937_64 rng(4096);
  std::uniform_real_distribution<double> u(lo, hi);
  std::vector<double> in(kN + 8);
  for (auto& v : in) v = u(rng);
  std::printf("%-28s", label);
  for (size_t n : {size_t{1}, size_t{2}, size_t{3}, size_t{4}, size_t{7}}) {
    const double per_value = Median(
        [&] {
          double acc = 0.0;
          for (size_t i = 0; i < kN; i += 8) acc += LocalN(f, &in[i], n);
          g_sink = acc;
        },
        kN / 8);
    std::printf(" %9.1f", per_value);
  }
  std::printf("\n");
}

}  // namespace

int main() {
  if (!corvus_test::ReportAndCheckTarget()) return 1;
  // std::getenv: read once at startup, as in expect_target.h (C4996 there).
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#endif
  const char* ftz = std::getenv("CORVUS_BENCH_FTZ");
#if defined(_MSC_VER)
#pragma warning(pop)
#endif
  if (ftz != nullptr && std::strcmp(ftz, "1") == 0) {
    if (!SetFlush()) {
      std::printf("CORVUS_BENCH_FTZ: no flush-mode register access here\n");
      return 1;
    }
    std::printf("flush-to-zero and denormals-are-zero ON\n");
  }
  std::printf("%-28s %9s %9s %9s %9s\n", "ns per value", "batch", "array",
              "local", "scalar");
  Run("erfinv  [-0.5, 0.5]", corvus::erfinv, corvus::erfinv, -0.5, 0.5);
  Run("erfinv  [-0.999, 0.999]", corvus::erfinv, corvus::erfinv, -0.999, 0.999);
  Run("erfcinv [0.5, 1.5]", corvus::erfcinv, corvus::erfcinv, 0.5, 1.5);
  Run("erfcinv (0, 2) (probit)", corvus::erfcinv, corvus::erfcinv, 1e-300, 2.0);
  Run("erf     [-3, 3]", corvus::erf, corvus::erf, -3.0, 3.0);
  Run("lgamma  [1, 21]", corvus::lgamma, corvus::lgamma, 1.0, 21.0);
  Run("exp     [-20, 20]", corvus::exp, corvus::exp, -20.0, 20.0);
  std::printf("\n%-28s %9s %9s %9s %9s %9s\n", "ns per CALL, span in place",
              "n=1", "n=2", "n=3", "n=4", "n=7");
  RunShort("erfinv  [-0.5, 0.5]", corvus::erfinv, -0.5, 0.5);
  RunShort("erfcinv (0, 2) (probit)", corvus::erfcinv, 1e-300, 2.0);
  RunShort("erf     [-3, 3]", corvus::erf, -3.0, 3.0);
  RunShort("exp     [-20, 20]", corvus::exp, -20.0, 20.0);
  return 0;
}
