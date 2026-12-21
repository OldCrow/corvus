// IEEE edges by exact bits on every path, and no access outside a span (#129,
// from the 2026-12 audit, docs/PLACEMENT-SIMD-THREADING-AUDIT.md §3.4).
//
// For each of the 27 public span functions, over a pool of special values and
// region-spanning finite values (all values for unary functions, all pairs
// for binary ones, all triples of the special pool for ternary ones):
//
//  1. Reference: each row evaluated as a span of one; the scalar entry point
//     (double f(double...)) must return the same bits.
//  2. NaN contract (include/corvus/corvus.h): a NaN argument returns the LAST
//     NaN argument's bits exactly, payload and sign included, and a
//     signalling NaN passes through unquieted (docs/ACCURACY.md, "deliberate
//     deviation"); lbeta returns a quiet NaN.
//  3. Path identity, exact bits including NaN bits: every length 1..17 and 33
//     at several rotations, so rows reach every lane and tail position; in
//     place over each input; and the whole pool as one long span, out of
//     place and in place. A tail or lane defect shows as a bit difference,
//     a canonicalised NaN included (test_span1 compares NaNs by class only).
//  4. Spans that end at, or start at, an unmapped page, and zero-length spans
//     that point into one. A read or write outside the span faults.
//
// Seeded-defect evidence (audit §3.4): a span-of-one NaN canonicalised, a
// one-element over-read in LoadTail, and tail NaNs canonicalised all fail
// here; the rest of the suite missed the over-read and most of the third.
// Run per tier under CORVUS_EXPECT_TARGET (the capped sweep): the multi-
// element tail exists only where a vector holds 4 or 8 lanes (x86); on a
// 2-lane target the tail is at most one element.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <span>
#include <vector>

#include "corvus/corvus.h"
#include "expect_target.h"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace {

using S = std::span<const double>;
using O = std::span<double>;

struct Fn {
  const char* name;
  int arity;
  void (*u1)(S, O) noexcept;
  void (*u2)(S, S, O) noexcept;
  void (*u3)(S, S, S, O) noexcept;
  // Scalar entry points (#42, #110): same bits as a span of one.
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
#undef F1
#undef F2
#undef F3

uint64_t Bits(double d) {
  uint64_t u;
  std::memcpy(&u, &d, 8);
  return u;
}
double FromBits(uint64_t u) {
  double d;
  std::memcpy(&d, &u, 8);
  return d;
}

void Call(const Fn& f, const double* a, const double* b, const double* c,
          double* o, size_t n) {
  if (f.arity == 1)
    f.u1(S(a, n), O(o, n));
  else if (f.arity == 2)
    f.u2(S(a, n), S(b, n), O(o, n));
  else
    f.u3(S(a, n), S(b, n), S(c, n), O(o, n));
}

int g_fail = 0;
void Fail(const char* fn, const char* what, size_t n, size_t i, double got,
          double want) {
  if (++g_fail <= 20)
    std::printf("FAIL %s %s n=%zu i=%zu got=%016llx want=%016llx\n", fn, what,
                n, i, static_cast<unsigned long long>(Bits(got)),
                static_cast<unsigned long long>(Bits(want)));
}

// Special values: every IEEE class, both signs, NaN payloads and a
// signalling NaN, plus three ordinary values so special and finite lanes mix.
std::vector<double> SpecialPool() {
  const double inf = std::numeric_limits<double>::infinity();
  const double dmin = std::numeric_limits<double>::min();
  const double dmax = std::numeric_limits<double>::max();
  const double sub = std::numeric_limits<double>::denorm_min();
  return {0.0,
          -0.0,
          sub,
          -sub,
          dmin,
          -dmin,
          0.25,
          0.5,
          -0.5,
          1.0,
          -1.0,
          2.0,
          30.0,
          -2.5,
          dmax,
          -dmax,
          inf,
          -inf,
          FromBits(0x7FF8000000001201ull),   // quiet, payload
          FromBits(0xFFF80000DEAD0002ull),   // quiet, negative, payload
          FromBits(0x7FF0000000000003ull)};  // signalling
}

// Finite values spread over the regions and branch points of the families:
// tiny and huge magnitudes, values around 1 and -1 by one ulp, poles of
// lgamma/digamma/trigamma, exp/expm1 overflow and underflow thresholds, the
// largest subnormal, the trig reduction scales, erf/erfinv region edges.
// Region boundaries specific to one kernel are the ULP gates' job; here the
// point is that lanes from different regions share a vector.
std::vector<double> RegionPool() {
  const double one_up = std::nextafter(1.0, 2.0);
  const double one_dn = std::nextafter(1.0, 0.0);
  const double big_sub = FromBits(0x000FFFFFFFFFFFFFull);
  const double v[] = {1e-300,
                      1e-200,
                      1e-20,
                      1e-8,
                      1e-5,
                      0.01,
                      0.1,
                      0.3,
                      0.75,
                      0.9,
                      0.99,
                      0.999999,
                      one_dn,
                      one_up,
                      1.5,
                      2.5,
                      3.0,
                      5.0,
                      6.5,
                      10.0,
                      26.0,
                      27.3,
                      50.0,
                      100.0,
                      700.0,
                      709.78,
                      710.0,
                      745.0,
                      1e5,
                      1e10,
                      1e16,
                      4503599627370496.0,
                      9.2233720368547758e18,
                      1e300,
                      1.5707963267948966,
                      3.141592653589793,
                      big_sub,
                      -1e-300,
                      -1e-8,
                      -0.3,
                      -0.99,
                      -one_dn,
                      -one_up,
                      -1.5,
                      -2.0,
                      -3.0,
                      -6.5,
                      -10.0,
                      -26.0,
                      -100.0,
                      -700.0,
                      -709.78,
                      -745.0,
                      -746.0,
                      -1e5,
                      -1e16,
                      -1e300,
                      -big_sub,
                      -1.5707963267948966};
  return std::vector<double>(std::begin(v), std::end(v));
}

// One mapped page between two unmapped ones.
struct Arena {
  char* base = nullptr;
  size_t page = 0;
  bool ok = false;
  Arena() {
#ifdef _WIN32
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    page = si.dwPageSize;
    base = static_cast<char*>(
        VirtualAlloc(nullptr, 3 * page, MEM_RESERVE, PAGE_NOACCESS));
    ok = base != nullptr &&
         VirtualAlloc(base + page, page, MEM_COMMIT, PAGE_READWRITE) != nullptr;
#else
    page = static_cast<size_t>(sysconf(_SC_PAGESIZE));
    void* m = mmap(nullptr, 3 * page, PROT_NONE, MAP_PRIVATE | MAP_ANON, -1, 0);
    base = m == MAP_FAILED ? nullptr : static_cast<char*>(m);
    ok = base != nullptr &&
         mprotect(base + page, page, PROT_READ | PROT_WRITE) == 0;
#endif
  }
  Arena(const Arena&) = delete;
  Arena& operator=(const Arena&) = delete;
  ~Arena() {
    if (base == nullptr) return;
#ifdef _WIN32
    VirtualFree(base, 0, MEM_RELEASE);
#else
    munmap(base, 3 * page);
#endif
  }
  double* End(size_t n) const {
    return reinterpret_cast<double*>(base + 2 * page) - n;
  }
  double* Begin() const { return reinterpret_cast<double*>(base + page); }
  double* Dead() const {
    return reinterpret_cast<double*>(base + 2 * page + 64);
  }
};

void CheckFunction(const Fn& f, const std::vector<double>& vals, Arena* ar) {
  const size_t nv = vals.size();
  size_t rows = nv;
  for (int k = 1; k < f.arity; ++k) rows *= nv;
  std::vector<double> a(rows), b(rows), c(rows), ref(rows), out(rows);
  for (size_t r = 0; r < rows; ++r) {
    a[r] = vals[r % nv];
    b[r] = vals[(r / nv) % nv];
    c[r] = vals[(r / nv / nv) % nv];
  }
  for (size_t r = 0; r < rows; ++r) Call(f, &a[r], &b[r], &c[r], &ref[r], 1);

  // 1b. The scalar entry point returns the span-of-one bits.
  for (size_t r = 0; r < rows; ++r) {
    const double s = f.arity == 1   ? f.s1(a[r])
                     : f.arity == 2 ? f.s2(a[r], b[r])
                                    : f.s3(a[r], b[r], c[r]);
    if (Bits(s) != Bits(ref[r])) Fail(f.name, "scalar entry", 1, r, s, ref[r]);
  }

  // 2. NaN contract.
  const bool is_lbeta = std::strcmp(f.name, "lbeta") == 0;
  for (size_t r = 0; r < rows; ++r) {
    const double args[3] = {a[r], b[r], c[r]};
    int last = -1;
    for (int k = 0; k < f.arity; ++k)
      if (std::isnan(args[k])) last = k;
    if (last < 0) continue;
    if (is_lbeta) {
      if (!std::isnan(ref[r]) || !(Bits(ref[r]) & 0x0008000000000000ull))
        Fail(f.name, "lbeta NaN not quiet", 1, r, ref[r], args[last]);
    } else if (Bits(ref[r]) != Bits(args[last])) {
      Fail(f.name, "NaN bits", 1, r, ref[r], args[last]);
    }
  }

  // 3a. Short spans at rotations; every rotation while the pool is small,
  // four once it is large (the ternary and binary pools).
  const size_t max_rot = rows > 500 ? 4 : 33;
  for (size_t n = 1; n <= 33; n = n < 17 ? n + 1 : 34) {
    for (size_t rot = 0; rot < n && rot < max_rot; ++rot) {
      for (size_t start = 0; start + n <= rows; start += n) {
        const size_t s0 = (start + rows - rot) % rows;
        if (s0 + n > rows) continue;
        Call(f, &a[s0], &b[s0], &c[s0], out.data(), n);
        for (size_t i = 0; i < n; ++i)
          if (Bits(out[i]) != Bits(ref[s0 + i]))
            Fail(f.name, "lane/tail", n, i, out[i], ref[s0 + i]);
        if (rot != 0) continue;
        for (int k = 0; k < f.arity; ++k) {  // in place over each input
          std::vector<double> t[3] = {{a.begin() + s0, a.begin() + s0 + n},
                                      {b.begin() + s0, b.begin() + s0 + n},
                                      {c.begin() + s0, c.begin() + s0 + n}};
          Call(f, t[0].data(), t[1].data(), t[2].data(), t[k].data(), n);
          for (size_t i = 0; i < n; ++i)
            if (Bits(t[k][i]) != Bits(ref[s0 + i]))
              Fail(f.name, "in place", n, i, t[k][i], ref[s0 + i]);
        }
      }
    }
  }

  // 3b. The whole pool as one long span: the drivers' main loop.
  Call(f, a.data(), b.data(), c.data(), out.data(), rows);
  for (size_t i = 0; i < rows; ++i)
    if (Bits(out[i]) != Bits(ref[i]))
      Fail(f.name, "long span", rows, i, out[i], ref[i]);
  for (int k = 0; k < f.arity; ++k) {
    std::vector<double> t[3] = {a, b, c};
    Call(f, t[0].data(), t[1].data(), t[2].data(), t[k].data(), rows);
    for (size_t i = 0; i < rows; ++i)
      if (Bits(t[k][i]) != Bits(ref[i]))
        Fail(f.name, "long span in place", rows, i, t[k][i], ref[i]);
  }

  // 4. Page ends, page starts and zero length.
  for (size_t n = 0; n <= 17; ++n) {
    for (int place = 0; place < 3; ++place) {
      if (place == 2 && n != 0) continue;
      double* p[4];
      for (int k = 0; k < 4; ++k)
        p[k] = place == 0   ? ar[k].End(n)
               : place == 1 ? ar[k].Begin()
                            : ar[k].Dead();
      for (size_t i = 0; i < n; ++i) {
        p[0][i] = a[i % rows];
        p[1][i] = b[i % rows];
        p[2][i] = c[i % rows];
      }
      Call(f, p[0], p[1], p[2], p[3], n);  // faults on a stray access
      for (size_t i = 0; i < n; ++i)
        if (Bits(p[3][i]) != Bits(ref[i % rows]))
          Fail(f.name, "page edge", n, i, p[3][i], ref[i % rows]);
    }
  }
}

}  // namespace

int main() {
  if (!corvus_test::ReportAndCheckTarget()) return 2;
  Arena ar[4];
  for (const Arena& x : ar)
    if (!x.ok) {
      std::printf("test_edge_paths: could not map a guard page\n");
      return 2;
    }
  std::vector<double> wide = SpecialPool();
  const std::vector<double> region = RegionPool();
  wide.insert(wide.end(), region.begin(), region.end());
  const std::vector<double> special = SpecialPool();
  for (const Fn& f : kFns) {
    // Ternary functions take the special pool only: all triples of the wide
    // pool would be 80^3 rows of the costliest kernels.
    CheckFunction(f, f.arity == 3 ? special : wide, ar);
  }
  std::printf("test_edge_paths: %s (%d failures)\n", g_fail ? "FAIL" : "PASS",
              g_fail);
  return g_fail ? 1 : 0;
}
