// Item 10: concurrent FIRST calls and reentrancy.
// Each round resets Highway's chosen-target state (GetChosenTarget().DeInit(),
// what a fresh process has), then releases T threads at once; each thread makes
// its first call through a different function's dispatch table and then a
// batch call. Oracle: every result equals the single-threaded bits.
// A watchdog fails the run instead of hanging.
#include <atomic>
#include <chrono>
#include <thread>
#include <vector>

#include "fns.h"
using namespace audit;

int main(int argc, char** argv) {
  const int rounds = argc > 1 ? std::atoi(argv[1]) : 3000;
  const unsigned T = std::max(4u, std::thread::hardware_concurrency());
  constexpr size_t kN = 37;
  const size_t nf = sizeof(kFns) / sizeof(kFns[0]);
  // single-threaded reference
  std::vector<std::vector<double>> a(nf), b(nf), c(nf), ref(nf);
  for (size_t i = 0; i < nf; ++i) {
    a[i].assign(kN, kFns[i].a), b[i].assign(kN, kFns[i].b),
        c[i].assign(kN, kFns[i].c), ref[i].resize(kN);
    for (size_t k = 0; k < kN; ++k) a[i][k] *= 1.0 + 0.001 * (double)k;
    if (kFns[i].arity == 3)
      for (size_t k = 0; k < kN; ++k) c[i][k] = kFns[i].c;  // keep x in (0,1)
    Call(kFns[i], a[i].data(), b[i].data(), c[i].data(), ref[i].data(), kN);
  }
  const char* tier = corvus::active_target();
  std::printf("target %s, %u threads, %d rounds, %zu functions\n", tier, T,
              rounds, nf);
  std::atomic<int> gate{0};
  std::atomic<long long> bad{0}, calls{0};
  std::atomic<bool> stop{false};
  std::atomic<int> done_round{0};
  std::vector<std::atomic<int>> ready(T);
  std::vector<std::thread> th;
  for (unsigned t = 0; t < T; ++t) {
    th.emplace_back([&, t] {
      std::vector<double> out(kN);
      int seen = 0;
      while (!stop.load(std::memory_order_acquire)) {
        const int g = gate.load(std::memory_order_acquire);
        if (g == seen) {
          continue;
        }  // spin: start together
        seen = g;
        for (size_t j = 0; j < nf; ++j) {
          const size_t i =
              (j + t + (size_t)g) % nf;       // different first fn per thread
          const size_t n = 1 + (t + j) % kN;  // lengths 1..37
          Call(kFns[i], a[i].data(), b[i].data(), c[i].data(), out.data(), n);
          for (size_t k = 0; k < n; ++k)
            if (Bits(out[k]) != Bits(ref[i][k])) bad.fetch_add(1);
          calls.fetch_add(1, std::memory_order_relaxed);
        }
        if (std::strcmp(corvus::active_target(), tier)) bad.fetch_add(1000000);
        ready[t].store(g, std::memory_order_release);
      }
    });
  }
  const auto t0 = std::chrono::steady_clock::now();
  bool timeout = false;
  for (int r = 1; r <= rounds && !timeout; ++r) {
    hwy::GetChosenTarget().DeInit();  // next call anywhere is a FIRST call
    gate.store(r, std::memory_order_release);
    for (unsigned t = 0; t < T; ++t)
      while (ready[t].load(std::memory_order_acquire) != r) {
        if (std::chrono::steady_clock::now() - t0 > std::chrono::seconds(150)) {
          timeout = true;
          break;
        }
      }
    done_round = r;
  }
  stop = true;
  gate.fetch_add(1);
  if (timeout) {
    std::printf("WATCHDOG: no progress, round %d\n", done_round.load());
    std::fflush(stdout);
    std::_Exit(3);
  }
  for (auto& x : th) x.join();
  std::printf("rounds %d, calls %lld, mismatches %lld -> %s\n",
              done_round.load(), calls.load(), bad.load(),
              bad.load() ? "FAIL" : "PASS");
  return bad.load() != 0;
}
