// Does a load just after a gather slow down at some page offset? (#120)
//
// Whole-page version of docs/bench-evidence/2026-11-26-kaby-v1.2.1/n7/
// gather_alias2.cpp, for 256-bit (AVX2) and 512-bit (AVX-512) gathers. The
// known window (Kaby Lake, Coffee Lake) is 0x7c0..0x7cf; another CPU's may be
// anywhere, so this looks at every byte of the page. No corvus code.
//
//   clang-cl /O2 /EHsc /std:c++20 tools\audit\gather_probe.cpp
//   c++ -O2 -std=c++20 tools/audit/gather_probe.cpp -o gather_probe
//
// No -march or /arch flag: the functions name their own target, and a width
// this CPU lacks is reported and skipped. Clang or GCC; not MSVC's cl.
//
// Each iteration does one gather, then one 8-byte load at the probed offset.
// The next gather's indices depend on both, so a load held back until after
// the gather lengthens the loop; one held back for less does not show. The
// "load" rows put a plain vector load in the gather's place, addressed the
// same way: an offset slow there too is not the gather's doing.
//
// Step 1: every 8th offset, in two passes over the page. Step 2:
// every byte around each slow one. Output: one line per kind and table
// position; -v adds every step-1 reading.
#include <immintrin.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace {

constexpr int kPage = 4096, kIters = 20000, kReps = 5;
constexpr double kSlow = 1.08;  // over the kind's median

alignas(4096) unsigned char g_probe[2 * kPage];
alignas(4096) unsigned char g_tab[2 * kPage];

using Clock = std::chrono::steady_clock;

double PerIter(Clock::time_point t0) {
  return std::chrono::duration<double, std::nano>(Clock::now() - t0).count() /
         kIters;
}

inline double Probe(const unsigned char* p) {
  __asm__ volatile("" : "+r"(p));  // the address is opaque
  double c;
  std::memcpy(&c, p, 8);
  return c;
}

// kKind: 0 = 64-bit indices, 1 = 32-bit indices, 2 = plain load.
template <int kKind>
__attribute__((target("avx2"))) double Run256(const double* table,
                                              const unsigned char* p) {
  const __m256i lane = _mm256_set_epi64x(3, 2, 1, 0);
  const __m128i lane32 = _mm_set_epi32(3, 2, 1, 0);
  double best = 1e30;
  for (int r = 0; r < kReps; ++r) {
    __m256i idx = lane;
    __m128i idx32 = lane32;
    double acc = 0.0;
    long long z = 0;
    const auto t0 = Clock::now();
    for (int i = 0; i < kIters; ++i) {
      __m256d g;
      if constexpr (kKind == 0) {
        g = _mm256_i64gather_pd(table, idx, 8);
      } else if constexpr (kKind == 1) {
        g = _mm256_i32gather_pd(table, idx32, 8);
      } else {
        g = _mm256_loadu_pd(table + z);
      }
      const double s = _mm256_cvtsd_f64(g) + Probe(p);
      acc += s;
      z = static_cast<long long>(s) - 1;
      idx = _mm256_add_epi64(lane, _mm256_set1_epi64x(z));
      idx32 = _mm_add_epi32(lane32, _mm_set1_epi32(static_cast<int>(z)));
    }
    best = std::min(best, PerIter(t0));
    if (acc != kIters) std::abort();
  }
  return best;
}

template <int kKind>
__attribute__((target("avx512f"))) double Run512(const double* table,
                                                 const unsigned char* p) {
  const __m512i lane = _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0);
  const __m256i lane32 = _mm256_set_epi32(7, 6, 5, 4, 3, 2, 1, 0);
  double best = 1e30;
  for (int r = 0; r < kReps; ++r) {
    __m512i idx = lane;
    __m256i idx32 = lane32;
    double acc = 0.0;
    long long z = 0;
    const auto t0 = Clock::now();
    for (int i = 0; i < kIters; ++i) {
      __m512d g;
      if constexpr (kKind == 0) {
        g = _mm512_i64gather_pd(idx, table, 8);
      } else if constexpr (kKind == 1) {
        g = _mm512_i32gather_pd(idx32, table, 8);
      } else {
        g = _mm512_loadu_pd(table + z);
      }
      const double s = _mm512_cvtsd_f64(g) + Probe(p);
      acc += s;
      z = static_cast<long long>(s) - 1;
      idx = _mm512_add_epi64(lane, _mm512_set1_epi64(z));
      idx32 = _mm256_add_epi32(lane32, _mm256_set1_epi32(static_cast<int>(z)));
    }
    best = std::min(best, PerIter(t0));
    if (acc != kIters) std::abort();
  }
  return best;
}

struct Kind {
  const char* name;
  double (*run)(const double*, const unsigned char*);
  bool wide;
};

// By hand: <cpuid.h>'s macros can clash with the MSVC headers' __cpuid.
struct Regs {
  std::uint32_t a, b, c, d;
};
Regs Cpuid(std::uint32_t leaf, std::uint32_t sub = 0) {
  Regs r;
  __asm__ volatile("cpuid"
                   : "=a"(r.a), "=b"(r.b), "=c"(r.c), "=d"(r.d)
                   : "a"(leaf), "c"(sub));
  return r;
}

// CPU support, and the OS saving the registers (XCR0).
bool Has(bool wide) {
  if (Cpuid(0).a < 7 || !(Cpuid(1).c & (1u << 27))) return false;
  std::uint32_t lo, hi;
  __asm__ volatile("xgetbv" : "=a"(lo), "=d"(hi) : "c"(0));
  const std::uint32_t need = wide ? 0xe6 : 0x6;
  return (lo & need) == need && (Cpuid(7).b & (1u << (wide ? 16 : 5))) != 0;
}

std::string CpuName() {
  Regs r[3];
  for (std::uint32_t i = 0; i < 3; ++i) r[i] = Cpuid(0x80000002u + i);
  char s[49] = {};
  std::memcpy(s, r, 48);
  return s;
}

double Median(std::vector<double> v) {
  std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
  return v[v.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  const bool verbose = argc > 1 && std::strcmp(argv[1], "-v") == 0;
  const Kind kinds[] = {
      {"gather256-i64", Run256<0>, false}, {"gather256-i32", Run256<1>, false},
      {"load256", Run256<2>, false},       {"gather512-i64", Run512<0>, true},
      {"gather512-i32", Run512<1>, true},  {"load512", Run512<2>, true},
  };
  std::printf("%s\nAVX2 %s, AVX-512F %s\n", CpuName().c_str(),
              Has(false) ? "yes" : "no", Has(true) ? "yes" : "no");
  std::printf("%-14s %5s %9s %9s  slow start offsets of the 8-byte load\n",
              "kind", "table", "median ns", "worst ns");
  for (const Kind& k : kinds) {
    if (!Has(k.wide)) {
      std::printf("%-14s skipped: this CPU or OS lacks it\n", k.name);
      continue;
    }
    for (int toff : {0x000, 0x340, 0x7c0, 0xa80, 0xff0}) {
      double* table = reinterpret_cast<double*>(g_tab + toff);
      std::fill(table, table + 8, 1.0);
      std::map<int, double> ns;
      // Two passes over the page, so that one burst of other work cannot
      // make an offset look slow.
      for (int pass = 0; pass < 2; ++pass) {
        for (int po = 0; po < kPage; po += 8) {
          const double t = k.run(table, g_probe + po);
          ns[po] = pass == 0 ? t : std::min(ns[po], t);
        }
      }
      std::vector<double> all;
      for (const auto& [po, t] : ns) all.push_back(t);
      const double mid = Median(all);
      if (verbose) {
        for (const auto& [po, t] : ns) {
          std::printf("  %s %#05x %#05x %7.2f\n", k.name, toff, po, t);
        }
      }
      std::map<int, double> fine;
      for (const auto& [po, t] : ns) {
        if (t <= mid * kSlow) continue;
        for (int q = std::max(0, po - 8); q <= std::min(kPage - 1, po + 8);
             ++q) {
          fine[q] = 1e30;
        }
      }
      // Three passes, spread out so that one burst of other work cannot spoil
      // them all. The gaps are spent running: a sleep lets the clock drop, and
      // the first readings after it look slow.
      for (int pass = 0; pass < 3 && !fine.empty(); ++pass) {
        const auto start = Clock::now();
        while (Clock::now() - start < std::chrono::milliseconds(300)) {
          k.run(table, g_probe);
        }
        for (auto& [q, t] : fine) t = std::min(t, k.run(table, g_probe + q));
      }
      std::string where;
      double worst = mid;
      int first = -1, last = -2;
      const auto flush = [&] {
        if (first < 0) return;
        char buf[32];
        std::snprintf(buf, sizeof buf, " 0x%03x-0x%03x", first, last);
        where += buf;
      };
      for (const auto& [q, t] : fine) {
        if (t <= mid * kSlow) continue;
        worst = std::max(worst, t);
        if (q != last + 1) {
          flush();
          first = q;
        }
        last = q;
      }
      flush();
      std::printf("%-14s 0x%03x %9.2f %9.2f %s\n", k.name, toff, mid, worst,
                  where.empty() ? " none" : where.c_str());
      std::fflush(stdout);
      std::fill(table, table + 8, 0.0);
    }
  }
  return 0;
}
