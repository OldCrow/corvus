// NEON audit probe 2: random inputs (uniform bit patterns, log-uniform, unit
// interval, integers) through every public function.
//  * item 3: span-of-1 result vs chunks of 1..5 (out of place and in place),
//    one long odd span, long span in place. Bit-for-bit.
//  * item 1: span-of-1 results are dumped; run against the native NEON build
//    and the x86-semantics emulation build, then cmp the dumps.
//   probe_rand [--dump FILE] [--n N]
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "corvus/corvus.h"

using std::span;
static uint64_t B(double x) { uint64_t b; std::memcpy(&b, &x, 8); return b; }
static double D(uint64_t b) { double x; std::memcpy(&x, &b, 8); return x; }

struct Fn {
  const char* name; int arity;
  std::function<void(const double* const*, double*, size_t)> call;
};
#define U(nm) {#nm, 1, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<double>(o, n)); }}
#define BI(nm) {#nm, 2, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<const double>(in[1], n), span<double>(o, n)); }}
#define TE(nm) {#nm, 3, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<const double>(in[1], n), span<const double>(in[2], n), span<double>(o, n)); }}
static std::vector<Fn> fns() {
  return {U(erf), U(erfc), U(lgamma), U(erfinv), U(erfcinv), U(digamma), U(trigamma), U(i0), U(i1), U(i0e), U(i1e),
          U(exp), U(expm1), U(log), U(log1p), U(log1pmx), U(cos), U(sin),
          BI(gamma_p), BI(gamma_q), BI(lbeta), BI(gamma_p_inv), BI(gamma_q_inv),
          TE(beta_p), TE(beta_q), TE(beta_p_inv), TE(beta_q_inv)};
}

static double draw(std::mt19937_64& g) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  switch (g() % 7) {
    case 0: return D(g());                                       // any bit pattern
    case 1: { double e = u(g) * 640 - 320; double v = std::pow(10.0, e); return (g() & 1) ? v : -v; }  // log-uniform
    case 2: return u(g);                                          // (0,1)
    case 3: return std::floor(u(g) * 40) - 10;                    // small integers incl negative
    case 4: return (u(g) * 80 - 40);                              // moderate
    case 5: return std::pow(10.0, u(g) * 16 - 8);                 // 1e-8..1e8 positive
    default: { double s[] = {0.0, -0.0, HUGE_VAL, -HUGE_VAL, std::nan(""), 1.0, 0.5, 2.0, 1e-308, 5e-324};
               return s[g() % 10]; }
  }
}

int main(int argc, char** argv) {
  const char* dump = nullptr; size_t N = 20001;
  for (int i = 1; i + 1 < argc; ++i) {
    if (!std::strcmp(argv[i], "--dump")) dump = argv[i + 1];
    if (!std::strcmp(argv[i], "--n")) N = std::strtoul(argv[i + 1], nullptr, 10);
  }
  FILE* df = dump ? std::fopen(dump, "wb") : nullptr;
  std::printf("active target: %s  N=%zu\n", corvus::active_target(), N);
  std::mt19937_64 g(0xC0DEC0DEull);
  size_t totalbad = 0;
  for (const Fn& f : fns()) {
    const int A = f.arity;
    std::vector<double> col[3];
    for (int k = 0; k < A; ++k) { col[k].resize(N); for (auto& x : col[k]) x = draw(g); }
    const double* in[3] = {col[0].data(), col[1].data(), col[2].data()};
    std::vector<double> ref(N);
    for (size_t i = 0; i < N; ++i) {
      const double a[3] = {col[0][i], A > 1 ? col[1][i] : 0, A > 2 ? col[2][i] : 0};
      const double* p[3] = {&a[0], &a[1], &a[2]};
      f.call(p, &ref[i], 1);
    }
    if (df) std::fwrite(ref.data(), 8, N, df);
    size_t bad[5] = {0, 0, 0, 0, 0};
    std::string first[5];
    auto chk = [&](int cls, size_t i, double got, const char* what) {
      if (B(got) != B(ref[i])) {
        if (!bad[cls]++) {
          char s[200]; std::snprintf(s, sizeof s, "%s i=%zu got %016llx want %016llx args %016llx %016llx %016llx", what, i,
                                     (unsigned long long)B(got), (unsigned long long)B(ref[i]), (unsigned long long)B(col[0][i]),
                                     (unsigned long long)B(A > 1 ? col[1][i] : 0), (unsigned long long)B(A > 2 ? col[2][i] : 0));
          first[cls] = s;
        }
      }
    };
    // (0) one long odd span
    { std::vector<double> o(N); f.call(in, o.data(), N); for (size_t i = 0; i < N; ++i) chk(0, i, o[i], "long"); }
    // (1) chunks of sizes 1..5 cycling, out of place
    { std::vector<double> o(N); size_t i = 0, s = 0;
      while (i < N) { size_t n = 1 + (s++ % 5); if (i + n > N) n = N - i;
        const double* p[3] = {in[0] + i, in[1] + i, in[2] + i}; f.call(p, o.data() + i, n); i += n; }
      for (size_t j = 0; j < N; ++j) chk(1, j, o[j], "chunk15"); }
    // (2) chunks 1..5 in place on arg0 (and arg A-1 for A>1)
    for (int al = 0; al < A; ++al) {
      std::vector<double> c[3] = {col[0], col[1], col[2]};
      size_t i = 0, s = 0;
      while (i < N) { size_t n = 1 + (s++ % 5); if (i + n > N) n = N - i;
        const double* p[3] = {c[0].data() + i, c[1].data() + i, c[2].data() + i}; f.call(p, c[al].data() + i, n); i += n; }
      for (size_t j = 0; j < N; ++j) chk(2, j, c[al][j], "chunk15_inplace");
    }
    // (3) long in place on each arg
    for (int al = 0; al < A; ++al) {
      std::vector<double> c[3] = {col[0], col[1], col[2]};
      const double* p[3] = {c[0].data(), c[1].data(), c[2].data()}; f.call(p, c[al].data(), N);
      for (size_t j = 0; j < N; ++j) chk(3, j, c[al][j], "long_inplace");
    }
    // (4) sizes 2W+1 sweep: every n in 1..9 on the first n elements and on a shifted (unaligned) start
    for (size_t off = 0; off < 3; ++off) for (size_t n = 1; n <= 9; ++n) {
      std::vector<double> o(n);
      const double* p[3] = {in[0] + off, in[1] + off, in[2] + off}; f.call(p, o.data(), n);
      for (size_t j = 0; j < n; ++j) chk(4, off + j, o[j], "n1..9");
    }
    std::printf("%-12s long %zu chunk15 %zu chunk15_inplace %zu long_inplace %zu n1..9 %zu\n", f.name, bad[0], bad[1], bad[2], bad[3], bad[4]);
    for (int c = 0; c < 5; ++c) { totalbad += bad[c]; if (bad[c]) std::printf("    first: %s\n", first[c].c_str()); }
  }
  std::printf("total mismatches %zu\n", totalbad);
  if (df) std::fclose(df);
  return totalbad ? 1 : 0;
}
