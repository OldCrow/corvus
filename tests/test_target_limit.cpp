// limit_target() / clear_target_limit() (#128): a run-time limit moves both
// active_target() and the kernels, a refused name changes nothing, and
// clearing restores the starting target.
//
// The kernel check reads cos(1), whose last bit differs between the tiers
// with FMA and those without (docs/PLACEMENT-SIMD-THREADING-AUDIT.md §3.5):
// 0x3FE14A280FB5068B on AVX2, the AVX-512 tiers and NEON, 0x3FE14A280FB5068C
// on SSE4, SSSE3 and SSE2. So a limit that moved only the reported name would
// fail here. That the limited results equal a compile-time-capped build's,
// bit for bit, is shown by the v1.3.0 validation (PLAN.md), not here.
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <span>
#include <string>

#include "corvus/corvus.h"
#include "expect_target.h"

namespace {

int g_fail = 0;
void Check(bool ok, const char* what, const char* name) {
  if (ok) return;
  ++g_fail;
  std::printf("FAIL %s (%s); active_target() = %s\n", what, name,
              corvus::active_target());
}

uint64_t Cos1Bits() {
  const double in = 1.0;
  double out = 0.0;
  corvus::cos(std::span<const double>(&in, 1), std::span<double>(&out, 1));
  uint64_t u;
  std::memcpy(&u, &out, 8);
  return u;
}

// Expected cos(1) bits per target, 0 where this test does not know them.
uint64_t ExpectedCos1(const std::string& t) {
  if (t == "SSE4" || t == "SSSE3" || t == "SSE2") return 0x3FE14A280FB5068Cull;
  if (t == "AVX2" || t.rfind("AVX3", 0) == 0 || t == "AVX10_2" ||
      t.rfind("NEON", 0) == 0)
    return 0x3FE14A280FB5068Bull;
  return 0;
}

}  // namespace

int main() {
  if (!corvus_test::ReportAndCheckTarget()) return 2;
  const std::string start = corvus::active_target();

  // Every target name Highway uses on the fleet's architectures, plus names
  // that must be refused.
  const char* const names[] = {"AVX10_2", "AVX3_SPR",  "AVX3_ZEN4", "AVX3_DL",
                               "AVX3",    "AVX2",      "SSE4",      "SSSE3",
                               "SSE2",    "NEON_BF16", "NEON",      "SVE2",
                               "SVE",     "EMU128",    "SCALAR"};
  int accepted = 0;
  for (const char* n : names) {
    const std::string before = corvus::active_target();
    if (corvus::limit_target(n)) {
      ++accepted;
      Check(std::strcmp(corvus::active_target(), n) == 0,
            "accepted limit not reported by active_target()", n);
      const uint64_t want = ExpectedCos1(n);
      if (want != 0)
        Check(Cos1Bits() == want, "kernel did not move to the limited target",
              n);
      std::printf("  limit_target(%s): accepted\n", n);
    } else {
      Check(before == corvus::active_target(), "refused limit changed dispatch",
            n);
    }
  }
  Check(accepted >= 1, "no target accepted", start.c_str());

  // The starting target is always accepted (it is compiled and runnable).
  Check(corvus::limit_target(start.c_str()), "starting target refused",
        start.c_str());

  const char* const refused[] = {"", "avx2", "AVX2 ", "NOT_A_TARGET"};
  for (const char* n : refused) {
    const std::string before = corvus::active_target();
    Check(!corvus::limit_target(n), "invalid name accepted", n);
    Check(before == corvus::active_target(), "refused name changed dispatch",
          n);
  }
  Check(!corvus::limit_target(nullptr), "null name accepted", "nullptr");

  corvus::clear_target_limit();
  Check(start == corvus::active_target(), "clear did not restore the start",
        start.c_str());
  const uint64_t want = ExpectedCos1(start);
  if (want != 0)
    Check(Cos1Bits() == want, "kernel did not return after clear",
          start.c_str());

  std::printf("test_target_limit: %s (%d accepted targets, %d failures)\n",
              g_fail ? "FAIL" : "PASS", accepted, g_fail);
  return g_fail ? 1 : 0;
}
