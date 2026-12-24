// limit_target() / clear_target_limit() (#128): a run-time limit moves both
// active_target() and the kernels, a refused name changes nothing, and
// clearing restores the starting target.
//
// The kernel check reads cos(1), whose last bit differs between the tiers
// with FMA and those without (docs/ACCURACY.md, "Do results differ between machines?"):
// 0x3FE14A280FB5068B on AVX2, the AVX-512 tiers and NEON, 0x3FE14A280FB5068C
// on SSE4, SSSE3 and SSE2. So a limit that moved only the reported name would
// fail here. That the limited results equal a compile-time-capped build's,
// bit for bit, is shown by the v1.3.0 validation (PLAN.md), not here.
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <span>
#include <string>
#include <thread>
#include <vector>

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

// Threads whose first corvus calls come right after `set` returns must all run
// at `want`. The workers wait outside corvus while `set` runs, as the contract
// asks. Returns the number of rounds in which some call ran elsewhere.
template <class Set>
int WrongRounds(const char* want, Set set) {
  constexpr int kThreads = 4, kRounds = 500, kCalls = 20;
  std::atomic<int> round{0}, done{0};
  std::atomic<bool> wrong{false};
  std::vector<std::thread> workers;
  for (int i = 0; i < kThreads; ++i)
    workers.emplace_back([&] {
      for (int r = 1; r <= kRounds; ++r) {
        while (round.load() < r) std::this_thread::yield();
        for (int k = 0; k < kCalls; ++k)
          if (std::strcmp(corvus::active_target(), want) != 0) wrong = true;
        ++done;
      }
    });
  int bad = 0;
  for (int r = 1; r <= kRounds; ++r) {
    set();
    wrong = false;
    done = 0;
    round = r;
    while (done.load() < kThreads) std::this_thread::yield();
    if (wrong) ++bad;
  }
  for (std::thread& t : workers) t.join();
  return bad;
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

  // First calls from several threads right after a limit, and right after a
  // refusal. A name this build has but the CPU cannot run takes the refusal
  // path that lifts the limit and restores it. Only a target below the
  // starting one can show the fault.
  for (const char* n : names) {
    if (start == n || !corvus::limit_target(n)) continue;
    const int set = WrongRounds(n, [n] { (void)corvus::limit_target(n); });
    Check(set == 0, "a thread's first call missed the limit", n);
    int kept = 0;
    for (const char* u : names) {
      if (corvus::limit_target(u)) continue;
      (void)corvus::limit_target(n);
      kept += WrongRounds(n, [u] { (void)corvus::limit_target(u); });
    }
    Check(kept == 0, "a thread's first call escaped a refused limit", n);
    std::printf(
        "  threads after limit_target(%s): %d wrong rounds, %d after "
        "refusals\n",
        n, set, kept);
  }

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
