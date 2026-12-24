// What turns flush-to-zero on here, and what switching it costs (#137).
// Standalone: no corvus, no Highway. ftz_startup.sh builds and runs it.
//
//   ftz_probe state    flush bits at startup, in a new thread, in a new
//                      thread after this one sets them, and whether
//                      <cfenv>'s FE_DFL_ENV clears them and fesetenv puts
//                      them back
//   ftz_probe cost     ns per iteration around a dependent chain of k
//                      multiply-adds: with FTZ on and no switch; with two
//                      register writes that change nothing; with the
//                      guard's clear and restore; with FTZ off once around
//                      the whole loop
//
// Reading `cost`: the switch column less the no-switch column is a fixed
// price at k = 0. Where it grows with k, a mode change also stops one
// iteration overlapping the next. The instructions run in user mode, so the
// operating system should not matter; `state` is what it and the compiler
// decide.
#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
constexpr uint64_t kFlush = 0x8040;  // FTZ | DAZ
static uint64_t Read() { return _mm_getcsr(); }
static void Write(uint64_t v) { _mm_setcsr(static_cast<unsigned>(v)); }
#define PROBE_REG "+x"
#elif defined(__aarch64__)
constexpr uint64_t kFlush = uint64_t{1} << 24;  // FZ
static uint64_t Read() {
  uint64_t v;
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(v));
  return v;
}
static void Write(uint64_t v) {
  __asm__ __volatile__("msr fpcr, %0" : : "r"(v) : "memory");
}
#define PROBE_REG "+w"
#else
#error "ftz_probe: x86-64 or AArch64, GCC or Clang (clang-cl on Windows)"
#endif

namespace {

unsigned long long Flush() { return Read() & kFlush; }

unsigned long long FlushInNewThread() {
  unsigned long long v = 0;
  std::thread([&] { v = Flush(); }).join();
  return v;
}

int State() {
  std::printf("startup: main=%#llx", Flush());
  std::printf(" new thread=%#llx\n", FlushInNewThread());
  Write(Read() | kFlush);
  std::printf("after main sets %#llx: new thread=%#llx\n",
              static_cast<unsigned long long>(kFlush), FlushInNewThread());
  std::fenv_t env;
  std::fegetenv(&env);
  std::fesetenv(FE_DFL_ENV);
  const unsigned long long cleared = Flush();
  std::fesetenv(&env);
  std::printf("fesetenv(FE_DFL_ENV): %#llx, then fesetenv(saved): %#llx\n",
              cleared, Flush());
  return 0;
}

inline void Opaque(double& x) { __asm__ __volatile__("" : PROBE_REG(x)); }

enum Mode { kNone, kSameValue, kSwitch };
volatile double g_sink;

double Time(Mode mode, int k) {
  constexpr int kN = 4096;
  std::vector<double> t(201);
  for (double& u : t) {
    const auto t0 = std::chrono::steady_clock::now();
    double sum = 0.0;
    for (int i = 0; i < kN; ++i) {
      double x = i * 1e-3;
      Opaque(x);
      const uint64_t old = Read();
      if (mode == kSameValue) Write(old);
      if (mode == kSwitch) Write(old & ~kFlush);
      for (int j = 0; j < k; ++j) {
        x = x * 0.999 + 0.001;
        Opaque(x);
      }
      if (mode == kSameValue) Write(old);
      if (mode == kSwitch) Write(Read() | kFlush);
      sum += x;
    }
    g_sink = sum;
    const auto t1 = std::chrono::steady_clock::now();
    u = std::chrono::duration<double, std::nano>(t1 - t0).count() / kN;
  }
  std::nth_element(t.begin(), t.begin() + 100, t.end());
  return t[100];
}

int Cost() {
  std::printf("%-6s %10s %12s %10s %12s\n", "chain", "no switch", "same value",
              "switch", "FTZ off once");
  for (int k : {0, 4, 16, 40}) {
    Write(Read() | kFlush);
    const double none = Time(kNone, k);
    const double same = Time(kSameValue, k);
    const double sw = Time(kSwitch, k);
    Write(Read() & ~kFlush);
    const double off = Time(kNone, k);
    std::printf("k=%-4d %10.1f %12.1f %10.1f %12.1f\n", k, none, same, sw, off);
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && !std::strcmp(argv[1], "state")) return State();
  if (argc == 2 && !std::strcmp(argv[1], "cost")) return Cost();
  std::fprintf(stderr, "usage: ftz_probe state|cost\n");
  return 2;
}
