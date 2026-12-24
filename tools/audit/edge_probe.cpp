// Audit Part 1 probe: IEEE edge values and path identity for every public
// corvus function, on every Highway target this process can select.
//
//   edge_probe <edges.txt> <results.tsv> [--tiers=all|native] [--paths=0|1]
//              [--fn=<name>] [--limit=<tier>]
//
// For each tier it (1) evaluates every row as a span of one and writes the
// result bits, and (2) holds every other path to those bits exactly
// (NaN payload and sign included):
//   * the element at every lane position of full vectors and of the tail,
//     for every span length 1..17 (2W+1 for W = 8) and 33, 1001, in list
//     order AND in a shuffled order (mixed regions per vector);
//   * in place, out aliasing each input in turn;
//   * the scalar entry point (all 27 functions have one since v1.3.0).
// Tier selection: uncapped build + hwy::SetSupportedTargetsForTest (the
// mechanism Highway's own tests use). In a capped build, and off x86, pass
// --tiers=native: it runs whatever tier is active, by that tier's own name.
// --limit=<tier> calls corvus::limit_target() first and then runs that tier
// as native does (#128: a run-time limit must give a capped build's bits).
// A run that evaluates no row fails, and so does one whose tier is no longer
// the active target after its rows.
#include <corvus/corvus.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <span>
#include <string>
#include <vector>

#include "hwy/targets.h"

namespace {
using S = std::span<const double>;
using O = std::span<double>;
using U1 = void (*)(S, O) noexcept;
using U2 = void (*)(S, S, O) noexcept;
using U3 = void (*)(S, S, S, O) noexcept;
using Sc1 = double (*)(double) noexcept;
using Sc2 = double (*)(double, double) noexcept;
using Sc3 = double (*)(double, double, double) noexcept;

struct Fn {
  const char* name;
  int arity;
  U1 u1;
  U2 u2;
  U3 u3;
  Sc1 s1;
  Sc2 s2;
  Sc3 s3;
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

struct Rows {
  std::vector<double> a[3];
  std::vector<size_t> line;  // index into the edges file
};

void Call(const Fn& f, const double* a, const double* b, const double* c,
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
const Tier kTiers[] = {
    {HWY_AVX3_ZEN4, "AVX3_ZEN4"}, {HWY_AVX3_DL, "AVX3_DL"},
    {HWY_AVX3, "AVX3"},           {HWY_AVX2, "AVX2"},
    {HWY_SSE4, "SSE4"},           {HWY_SSSE3, "SSSE3"},
    {HWY_SSE2, "SSE2"},
};

long long g_mismatch = 0;

void Report(const char* tier, const Fn& f, const char* what, size_t n,
            size_t pos, const double* a, const double* b, const double* c,
            double got, double want) {
  if (++g_mismatch > 400) return;
  std::printf("MISMATCH %s %s %s n=%zu pos=%zu args=%016llx", tier, f.name,
              what, n, pos, (unsigned long long)Bits(*a));
  if (f.arity >= 2) std::printf(",%016llx", (unsigned long long)Bits(*b));
  if (f.arity >= 3) std::printf(",%016llx", (unsigned long long)Bits(*c));
  std::printf(" got=%016llx alone=%016llx\n", (unsigned long long)Bits(got),
              (unsigned long long)Bits(want));
}

// Hold every path over `r` (in the given order) to ref.
void PathChecks(const char* tier, const Fn& f, const Rows& r,
                const std::vector<double>& ref, bool heavy) {
  const size_t M = ref.size();
  const double* A = r.a[0].data();
  const double* B = f.arity >= 2 ? r.a[1].data() : A;
  const double* C = f.arity >= 3 ? r.a[2].data() : A;
  std::vector<double> out(1100), buf(1100);
  const size_t sizes[] = {1,  2,  3,  4,  5,  6,  7,  8,  9,   10,
                          11, 12, 13, 14, 15, 16, 17, 33, 1001};
  for (size_t n : sizes) {
    if (n > M) continue;
    const size_t step = n <= 17 ? 1 : (n / 3);
    for (size_t s = 0; s + n <= M; s += step) {
      // out of place (output at a different offset each time)
      double* o = out.data() + (s % 7);
      Call(f, A + s, B + s, C + s, o, n);
      for (size_t j = 0; j < n; ++j)
        if (Bits(o[j]) != Bits(ref[s + j]))
          Report(tier, f, "window", n, j, A + s + j, B + s + j, C + s + j, o[j],
                 ref[s + j]);
      if (!heavy && n > 9 && n <= 17) continue;
      // in place: out aliases each input in turn
      for (int k = 0; k < f.arity; ++k) {
        const double* src = k == 0 ? A : k == 1 ? B : C;
        std::memcpy(buf.data(), src + s, n * 8);
        const double* pa = k == 0 ? buf.data() : A + s;
        const double* pb = k == 1 ? buf.data() : B + s;
        const double* pc = k == 2 ? buf.data() : C + s;
        Call(f, pa, pb, pc, buf.data(), n);
        for (size_t j = 0; j < n; ++j)
          if (Bits(buf[j]) != Bits(ref[s + j]))
            Report(tier, f,
                   k == 0   ? "inplace0"
                   : k == 1 ? "inplace1"
                            : "inplace2",
                   n, j, A + s + j, B + s + j, C + s + j, buf[j], ref[s + j]);
      }
    }
  }
  // scalar entry points
  for (size_t i = 0; i < M; ++i) {
    double v;
    if (f.s1)
      v = f.s1(A[i]);
    else if (f.s2)
      v = f.s2(A[i], B[i]);
    else if (f.s3)
      v = f.s3(A[i], B[i], C[i]);
    else
      break;
    if (Bits(v) != Bits(ref[i]))
      Report(tier, f, "scalar", 1, 0, A + i, B + i, C + i, v, ref[i]);
  }
  // all inputs the same span (inputs may alias each other), and out too
  if (f.arity >= 2) {
    for (size_t s = 0; s + 9 <= M; s += 5) {
      // only meaningful as "a op a": compare against alone-evaluation
      double alone[9], got[9];
      for (size_t j = 0; j < 9; ++j)
        Call(f, A + s + j, A + s + j, A + s + j, alone + j, 1);
      std::memcpy(got, A + s, 72);
      Call(f, got, got, got, got, 9);
      for (size_t j = 0; j < 9; ++j)
        if (Bits(got[j]) != Bits(alone[j]))
          Report(tier, f, "allalias", 9, j, A + s + j, A + s + j, A + s + j,
                 got[j], alone[j]);
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) return 2;
  bool all = true, paths = true;
  const char* only = nullptr;
  const char* limit = nullptr;
  for (int i = 3; i < argc; ++i) {
    if (!std::strncmp(argv[i], "--limit=", 8)) limit = argv[i] + 8, all = false;
    if (!std::strcmp(argv[i], "--tiers=native")) all = false;
    if (!std::strcmp(argv[i], "--paths=0")) paths = false;
    if (!std::strncmp(argv[i], "--fn=", 5)) only = argv[i] + 5;
  }
  // Load rows grouped by function.
  std::vector<Rows> rows(std::size(kFns));
  {
    FILE* in = std::fopen(argv[1], "r");
    if (!in) return 2;
    char line[256];
    size_t ln = 0;
    while (std::fgets(line, sizeof line, in)) {
      char name[32];
      unsigned long long u[3] = {0, 0, 0};
      const int k =
          std::sscanf(line, "%31s %llx %llx %llx", name, &u[0], &u[1], &u[2]);
      for (size_t fi = 0; fi < std::size(kFns); ++fi) {
        if (!std::strcmp(kFns[fi].name, name) && k - 1 == kFns[fi].arity) {
          for (int j = 0; j < 3; ++j) rows[fi].a[j].push_back(FromBits(u[j]));
          rows[fi].line.push_back(ln);
        }
      }
      ++ln;
    }
    std::fclose(in);
  }
  FILE* res = std::fopen(argv[2], "w");
  if (!res) return 2;

  std::printf("native active target: %s\n", corvus::active_target());
  if (limit && (!corvus::limit_target(limit) ||
                std::strcmp(corvus::active_target(), limit) != 0)) {
    std::printf("FAIL: limit_target(%s) refused or not in effect (%s)\n", limit,
                corvus::active_target());
    return 2;
  }
  std::vector<Tier> tiers(std::begin(kTiers), std::end(kTiers));
  if (!all) tiers.assign(1, Tier{0, corvus::active_target()});
  size_t evaluated = 0;
  // Read before the first mock below: SetSupportedTargetsForTest replaces CPU
  // detection, so a tier this CPU lacks would dispatch and die on SIGILL. Only
  // for --tiers=all: this call resets Highway's dispatch to the best target,
  // which would cancel --limit (#128).
  const int64_t supported = all ? hwy::SupportedTargets() : 0;
  for (const Tier& t : tiers) {
    if (all) {
      if ((supported & t.bit) == 0) {
        std::printf("tier %s: not supported by this CPU, skipped\n", t.name);
        continue;
      }
      hwy::SetSupportedTargetsForTest(t.bit);
      if (std::strcmp(corvus::active_target(), t.name) != 0) {
        std::printf(
            "tier %s: not selectable here (dispatch gave %s), skipped\n",
            t.name, corvus::active_target());
        continue;
      }
    }
    std::printf("tier %s: active_target() = %s\n", t.name,
                corvus::active_target());
    std::fflush(stdout);
    for (size_t fi = 0; fi < std::size(kFns); ++fi) {
      const Fn& f = kFns[fi];
      if (only && std::strcmp(only, f.name)) continue;
      const Rows& r = rows[fi];
      const size_t M = r.line.size();
      if (M == 0) continue;
      evaluated += M;
      std::vector<double> ref(M);
      for (size_t i = 0; i < M; ++i)
        Call(f, &r.a[0][i], &r.a[1][i], &r.a[2][i], &ref[i], 1);
      for (size_t i = 0; i < M; ++i)
        std::fprintf(res, "%s\t%zu\t%016llx\n", t.name, r.line[i],
                     (unsigned long long)Bits(ref[i]));
      if (!paths) continue;
      const long long before = g_mismatch;
      PathChecks(t.name, f, r, ref, f.arity < 3);
      // shuffled order: mixed regions and specials inside one vector
      Rows sh;
      std::vector<size_t> idx(M);
      for (size_t i = 0; i < M; ++i) idx[i] = i;
      std::mt19937_64 rng(20261220);
      std::shuffle(idx.begin(), idx.end(), rng);
      std::vector<double> ref2(M);
      for (int j = 0; j < 3; ++j) sh.a[j].resize(M);
      for (size_t i = 0; i < M; ++i) {
        for (int j = 0; j < 3; ++j) sh.a[j][i] = r.a[j][idx[i]];
        ref2[i] = ref[idx[i]];
      }
      PathChecks(t.name, f, sh, ref2, f.arity < 3);
      std::printf("  %-12s rows=%6zu path mismatches=%lld\n", f.name, M,
                  g_mismatch - before);
      std::fflush(stdout);
    }
    if (std::strcmp(corvus::active_target(), t.name) != 0) {
      std::printf("FAIL: tier %s ended on %s\n", t.name,
                  corvus::active_target());
      std::fclose(res);
      return 1;
    }
  }
  if (all) hwy::SetSupportedTargetsForTest(0);
  std::fclose(res);
  std::printf("TOTAL rows evaluated: %zu\n", evaluated);
  std::printf("TOTAL path mismatches: %lld\n", g_mismatch);
  if (evaluated == 0) {
    std::printf("FAIL: no row was evaluated\n");
    return 1;
  }
  return g_mismatch ? 1 : 0;
}
