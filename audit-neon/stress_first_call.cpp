// Item 4: concurrent FIRST calls through HWY_DYNAMIC_DISPATCH.
//
//   stress_first_call [--threads T] [--rounds R]
//
// Golden outputs for every public function are computed single-threaded first.
// Each round: hwy::GetChosenTarget().DeInit() puts the dispatcher back in its
// never-called state (the same state a fresh process has), T threads park on a
// start flag, are released together, and each makes its first corvus calls
// across several families (thread t starts at family t and walks the table, so
// every family is hit first by a different thread in different rounds, and
// several threads race on the same family at once). Every result is compared
// bit for bit with the golden outputs. Run it under TSan, and as many fresh
// processes as you like (stress_first_call.sh).
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <thread>
#include <vector>

#include "corvus/corvus.h"
#include "hwy/targets.h"

using std::span;
struct Fn { const char* name; int arity; std::function<void(const double* const*, double*, size_t)> call; };
#define U(nm) {#nm, 1, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<double>(o, n)); }}
#define BI(nm) {#nm, 2, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<const double>(in[1], n), span<double>(o, n)); }}
#define TE(nm) {#nm, 3, [](const double* const* in, double* o, size_t n) { corvus::nm(span<const double>(in[0], n), span<const double>(in[1], n), span<const double>(in[2], n), span<double>(o, n)); }}
static std::vector<Fn> fns() {
  return {U(erf), U(erfc), U(lgamma), U(erfinv), U(erfcinv), U(digamma), U(trigamma), U(i0), U(i1), U(i0e), U(i1e),
          U(exp), U(expm1), U(log), U(log1p), U(log1pmx), U(cos), U(sin),
          BI(gamma_p), BI(gamma_q), BI(lbeta), BI(gamma_p_inv), BI(gamma_q_inv),
          TE(beta_p), TE(beta_q), TE(beta_p_inv), TE(beta_q_inv)};
}

int main(int argc, char** argv) {
  int T = 8, R = 20;
  for (int i = 1; i + 1 < argc; ++i) {
    if (!std::strcmp(argv[i], "--threads")) T = std::atoi(argv[i + 1]);
    if (!std::strcmp(argv[i], "--rounds")) R = std::atoi(argv[i + 1]);
  }
  const auto F = fns();
  const size_t NF = F.size();
  const size_t N = 37;  // odd, > 2 vectors, has a tail
  // inputs valid for every family (in (0,1) so inverses and p-functions are all interior)
  std::vector<double> x(N), y(N), z(N);
  for (size_t i = 0; i < N; ++i) { x[i] = 0.03 + 0.9 * double(i) / N; y[i] = 0.5 + 0.17 * double(i); z[i] = 0.01 + 0.97 * double((i * 7) % N) / N; }
  auto run = [&](size_t f, std::vector<double>& out) {
    const double* in[3];
    if (F[f].arity == 1) { in[0] = x.data(); in[1] = nullptr; in[2] = nullptr; }
    else if (F[f].arity == 2) { in[0] = y.data(); in[1] = (std::strstr(F[f].name, "inv")) ? z.data() : x.data(); in[2] = nullptr; }
    else { in[0] = y.data(); in[1] = y.data(); in[2] = z.data(); }
    out.assign(N, -1.0);
    F[f].call(in, out.data(), N);
  };
  std::vector<std::vector<double>> golden(NF);
  for (size_t f = 0; f < NF; ++f) run(f, golden[f]);  // single-threaded; first call happens here

  size_t bad = 0, calls = 0;
  for (int r = 0; r < R; ++r) {
    hwy::GetChosenTarget().DeInit();  // back to the never-called state
    if (hwy::GetChosenTarget().IsInitialized()) { std::printf("DeInit did not reset\n"); return 3; }
    std::atomic<bool> go{false};
    std::atomic<int> ready{0};
    std::vector<std::thread> th;
    std::vector<size_t> tbad(T, 0), tcalls(T, 0);
    for (int t = 0; t < T; ++t) {
      th.emplace_back([&, t] {
        ready.fetch_add(1);
        while (!go.load(std::memory_order_acquire)) {}
        std::vector<double> out;
        const size_t span_len = 3 + (size_t(r) + size_t(t)) % 5;  // a few fns per thread
        for (size_t k = 0; k < span_len; ++k) {
          const size_t f = (size_t(t) * 5 + k * 3 + size_t(r)) % NF;
          if (k == 0 && (t % 4) == 3) (void)corvus::active_target();
          run(f, out);
          ++tcalls[t];
          if (std::memcmp(out.data(), golden[f].data(), N * 8) != 0) ++tbad[t];
        }
      });
    }
    while (ready.load() < T) {}
    go.store(true, std::memory_order_release);
    for (auto& h : th) h.join();
    if (!hwy::GetChosenTarget().IsInitialized()) { std::printf("dispatcher not initialised after round\n"); return 3; }
    for (int t = 0; t < T; ++t) { bad += tbad[t]; calls += tcalls[t]; }
  }
  std::printf("target=%s threads=%d rounds=%d calls=%zu result_mismatches=%zu\n", corvus::active_target(), T, R, calls, bad);
  return bad ? 1 : 0;
}
