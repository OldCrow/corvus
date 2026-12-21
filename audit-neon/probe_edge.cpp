// NEON audit probe: IEEE edge values x shapes (span of 1, lane positions with
// hostile fillers, tails sizes 1..5, in place, long odd size).
// Items 1 and 3 of docs/NEON-AUDIT.md. Public API only.
//
//   probe_edge [--dump FILE]     (exit 1 on any shape mismatch)
//
// Every case is compared BIT FOR BIT against the span-of-one result of the
// same inputs. The span-of-one results are dumped (function, args, result)
// so a later run on another target can be diffed line by line.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "corvus/corvus.h"

using std::span;
using Bits = uint64_t;

static Bits B(double x) { Bits b; std::memcpy(&b, &x, 8); return b; }
static double D(Bits b) { double x; std::memcpy(&x, &b, 8); return x; }
static bool isnan_b(Bits b) { return ((b >> 52) & 0x7ff) == 0x7ff && (b << 12) != 0; }

struct Fn {
  const char* name;
  int arity;
  // in[k] has n elements; out has n elements; out may equal in[alias] when alias>=0
  std::function<void(const double* const*, double*, size_t)> call;
};

#define U(nm) {#nm, 1, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<double>(o, n)); }}
#define BI(nm) {#nm, 2, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<const double>(in[1], n), span<double>(o, n)); }}
#define TE(nm) {#nm, 3, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<const double>(in[1], n), span<const double>(in[2], n), span<double>(o, n)); }}

static std::vector<Fn> fns() {
  return {U(erf), U(erfc), U(lgamma), U(erfinv), U(erfcinv), U(digamma), U(trigamma),
          U(i0), U(i1), U(i0e), U(i1e), U(exp), U(expm1), U(log), U(log1p), U(log1pmx),
          U(cos), U(sin),
          BI(gamma_p), BI(gamma_q), BI(lbeta), BI(gamma_p_inv), BI(gamma_q_inv),
          TE(beta_p), TE(beta_q), TE(beta_p_inv), TE(beta_q_inv)};
}

static double nxt(double x, int dir) { return std::nextafter(x, dir > 0 ? HUGE_VAL : -HUGE_VAL); }

static std::vector<double> basePool() {
  std::vector<double> v;
  auto add = [&](double x) { v.push_back(x); v.push_back(-x); };
  v.push_back(D(0x7ff8000000000000ull));  // qNaN
  v.push_back(D(0x7ff8000000000123ull));  // qNaN payload
  v.push_back(D(0xfff8000000000042ull));  // -qNaN payload
  v.push_back(D(0x7ff0000000000001ull));  // sNaN
  v.push_back(0.0); v.push_back(-0.0);
  const double dmin = 4.9406564584124654e-324;
  add(dmin); add(2 * dmin); add(D(0x000fffffffffffffull)); add(2.2250738585072014e-308);
  add(nxt(2.2250738585072014e-308, 1)); add(1.7976931348623157e308);
  add(nxt(1.7976931348623157e308, -1)); add(HUGE_VAL);
  for (double x : {1e-300, 1e-154, 1e-100, 1e-20, 1e-17, 1.1102230246251565e-16, 2.220446049250313e-16, 1e-10, 1e-8, 1e-5, 1e-3, 0.01, 0.1, 0.25})
    add(x);
  for (double x : {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0, 26.5, 27.0, 36.0, 38.0, 50.0, 100.0, 170.5, 171.7, 709.78, 710.0, 745.13, 746.0, 1000.0, 1e5, 1e10, 1e15, 4503599627370496.0, 9007199254740992.0, 9.223372036854776e18, 1e22, 1e300, 6.7e299, 1.0e308})
    add(x);
  for (double x : {1.0, 0.5, 2.0, 3.0, 0.25}) { add(nxt(x, 1)); add(nxt(x, -1)); }
  add(1.5707963267948966); add(3.141592653589793); add(6.283185307179586); add(1e6 * 1.5707963267948966);
  v.push_back(1.0 - 1.1102230246251565e-16); v.push_back(nxt(1.0 - 1.1102230246251565e-16, -1));
  v.push_back(-1.0 + 1.1102230246251565e-16);
  v.push_back(2.0 - 2.220446049250313e-16); v.push_back(0.75); v.push_back(0.9999999);
  return v;
}

static std::vector<double> subPool(const std::vector<double>& p, size_t want) {
  // deterministic subset keeping specials first
  std::vector<double> o;
  size_t step = (want && p.size() / want) ? p.size() / want : 1;
  for (size_t i = 0; i < p.size() && o.size() < want; i += step) o.push_back(p[i]);
  // always include NaN, +-0, +-inf, 1, 0.5
  for (double x : {D(0x7ff8000000000000ull), 0.0, -0.0, HUGE_VAL, -HUGE_VAL, 1.0, 0.5, -1.0, 2.0, 0.25, 0.75, 10.0, 1e300})
    o.push_back(x);
  return o;
}

struct Stat { size_t cases = 0, bad = 0; std::vector<std::string> ex; };

static std::string hx(Bits b) { char s[24]; std::snprintf(s, sizeof s, "%016llx", (unsigned long long)b); return s; }

int main(int argc, char** argv) {
  const char* dump = nullptr;
  for (int i = 1; i + 1 < argc; ++i) if (!std::strcmp(argv[i], "--dump")) dump = argv[i + 1];
  FILE* df = dump ? std::fopen(dump, "w") : nullptr;
  std::printf("active target: %s\n", corvus::active_target());

  const auto pool = basePool();
  const double fillers[] = {D(0x7ff8000000000000ull), HUGE_VAL, -HUGE_VAL, 0.0, -0.0, 1.0, 1.7976931348623157e308,
                            4.9406564584124654e-324, -1e300, 0.5, -2.5, 1e-300};
  const size_t NF = sizeof fillers / sizeof *fillers;
  int rc = 0;
  size_t grand = 0, grandbad = 0;

  for (const Fn& f : fns()) {
    const int A = f.arity;
    std::vector<double> P = A == 1 ? pool : subPool(pool, A == 2 ? 20 : 0);
    // enumerate argument tuples
    std::vector<std::vector<double>> tuples;
    {
      std::vector<size_t> idx(A, 0);
      for (;;) {
        std::vector<double> t(A);
        for (int k = 0; k < A; ++k) t[k] = P[idx[k]];
        tuples.push_back(t);
        int k = 0;
        while (k < A && ++idx[k] == P.size()) idx[k++] = 0;
        if (k == A) break;
      }
    }
    std::map<std::string, Stat> st;
    auto rec = [&](const char* cls, bool ok, const std::vector<double>& t, Bits got, Bits want, const std::string& extra) {
      Stat& s = st[cls]; ++s.cases; ++grand;
      if (!ok) {
        ++s.bad; ++grandbad;
        if (s.ex.size() < 4) {
          std::string e = "args(";
          for (double x : t) e += hx(B(x)) + " ";
          e += ") got " + hx(got) + " want " + hx(want) + " " + extra;
          s.ex.push_back(e);
        }
      }
    };
    std::vector<Bits> ref(tuples.size());
    size_t nanprop_bad = 0, nanpay_bad = 0, nannan = 0;
    for (size_t ti = 0; ti < tuples.size(); ++ti) {
      const auto& t = tuples[ti];
      const double* in[3]; double a[3];
      for (int k = 0; k < A; ++k) { a[k] = t[k]; in[k] = &a[k]; }
      double o = 123.456;
      f.call(in, &o, 1);
      ref[ti] = B(o);
      if (df) {
        std::fprintf(df, "%s", f.name);
        for (int k = 0; k < A; ++k) std::fprintf(df, " %s", hx(B(t[k])).c_str());
        std::fprintf(df, " %s\n", hx(B(o)).c_str());
      }
      // NaN propagation: any NaN arg -> NaN result; payload = quiet(last NaN arg) if finite payload kept
      int last = -1;
      for (int k = 0; k < A; ++k) if (std::isnan(t[k])) last = k;
      if (last >= 0) {
        ++nannan;
        if (!std::isnan(o)) { ++nanprop_bad; if (nanprop_bad <= 3) std::printf("  NANPROP %s: NaN arg%d -> %s\n", f.name, last, hx(B(o)).c_str()); }
        else if ((B(o) | (1ull << 51)) != (B(t[last]) | (1ull << 51))) {
          ++nanpay_bad;
          if (nanpay_bad <= 3) std::printf("  NANPAYLOAD %s: last NaN arg%d=%s -> %s\n", f.name, last, hx(B(t[last])).c_str(), hx(B(o)).c_str());
        }
      }
    }
    // shape tests
    for (size_t ti = 0; ti < tuples.size(); ++ti) {
      const auto& t = tuples[ti];
      const Bits want = ref[ti];
      // lane positions n=2,3,4,5 with filler elsewhere; x at each position
      for (size_t n = 2; n <= 5; ++n) {
        for (size_t pos = 0; pos < n; ++pos) {
          for (size_t fi = 0; fi < NF; fi += (n == 2 ? 1 : 5)) {
            std::vector<double> col[3];
            for (int k = 0; k < A; ++k) { col[k].assign(n, fillers[(fi + k) % NF]); col[k][pos] = t[k]; }
            const double* in[3] = {col[0].data(), col[1].data(), col[2].data()};
            std::vector<double> o(n, 7.0);
            f.call(in, o.data(), n);
            rec("lane", B(o[pos]) == want, t, B(o[pos]), want, "n=" + std::to_string(n) + " pos=" + std::to_string(pos) + " filler=" + hx(B(fillers[fi])));
          }
        }
      }
      // in place, each aliased arg, sizes 1..5, x at every position, neighbours = same tuple (live) or filler
      for (size_t n = 1; n <= 5; ++n) {
        for (int al = 0; al < A; ++al) {
          for (size_t pos = 0; pos < n; ++pos) {
            std::vector<double> col[3];
            for (int k = 0; k < A; ++k) { col[k].assign(n, fillers[(k * 3 + pos) % NF]); col[k][pos] = t[k]; }
            const double* in[3] = {col[0].data(), col[1].data(), col[2].data()};
            f.call(in, col[al].data(), n);  // out aliases in[al]
            rec("inplace", B(col[al][pos]) == want, t, B(col[al][pos]), want, "n=" + std::to_string(n) + " alias=" + std::to_string(al) + " pos=" + std::to_string(pos));
          }
        }
      }
    }
    // long odd size: cycle the whole tuple list at several phases, out-of-place and in place
    {
      const size_t NL = 1001;
      for (size_t phase = 0; phase < 5; ++phase) {
        std::vector<double> col[3];
        std::vector<size_t> who(NL);
        for (size_t i = 0; i < NL; ++i) who[i] = (i * 7 + phase * 13 + i / 3) % tuples.size();
        for (int k = 0; k < A; ++k) { col[k].resize(NL); for (size_t i = 0; i < NL; ++i) col[k][i] = tuples[who[i]][k]; }
        const double* in[3] = {col[0].data(), col[1].data(), col[2].data()};
        std::vector<double> o(NL);
        f.call(in, o.data(), NL);
        for (size_t i = 0; i < NL; ++i) rec("long", B(o[i]) == ref[who[i]], tuples[who[i]], B(o[i]), ref[who[i]], "i=" + std::to_string(i));
        // in place on the first arg
        std::vector<double> c0 = col[0];
        const double* in2[3] = {c0.data(), col[1].data(), col[2].data()};
        f.call(in2, c0.data(), NL);
        for (size_t i = 0; i < NL; ++i) rec("long_inplace", B(c0[i]) == ref[who[i]], tuples[who[i]], B(c0[i]), ref[who[i]], "i=" + std::to_string(i));
      }
    }
    std::printf("%-12s tuples=%zu  NaNcases=%zu nanprop_bad=%zu nanpayload_bad=%zu |", f.name, tuples.size(), nannan, nanprop_bad, nanpay_bad);
    bool anybad = nanprop_bad != 0;
    for (auto& kv : st) {
      std::printf(" %s %zu/%zu", kv.first.c_str(), kv.second.bad, kv.second.cases);
      if (kv.second.bad) anybad = true;
    }
    std::printf("\n");
    for (auto& kv : st) for (auto& e : kv.second.ex) std::printf("    MISMATCH[%s] %s\n", kv.first.c_str(), e.c_str());
    if (anybad) rc = 1;
  }
  std::printf("total cases %zu, shape mismatches %zu\n", grand, grandbad);
  if (df) std::fclose(df);
  return rc;
}
