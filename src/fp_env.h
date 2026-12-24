// Runs every public entry point with flush-to-zero and denormals-are-zero
// off (#137).
//
// Why: kernels scale tiny values through the subnormal range, so with
// FTZ/DAZ on they return wrong results for inputs that are not themselves
// subnormal (#132's sweep: erf(|x| < 2^-967) = 0, beta inverses at extreme
// shapes lose most digits). A caller does not always choose the mode: a
// GCC or Clang program linked with -ffast-math on Linux starts with FTZ and
// DAZ on (crtfastmath.o); on macOS and Windows it does not (measured, #137).
//
// How: FpEnvGuard reads the control register on entry. Only when a flush
// bit is set does it clear the flush bits for the call and put the
// caller's flush bits back afterwards; the default mode pays one register
// read and a predictable branch. The register is per thread, so the guard
// is thread-safe. Only the flush bits are touched: rounding mode and
// exception masks stay the caller's (outside the contract, corvus.h), and
// exception flags raised during the call are kept, not rolled back.
//
// Order: without strict FP semantics a compiler may move arithmetic, or a
// call it has proven reads no memory, across a control-register write. In a
// single-target build (the SSE2 cap) HWY_DYNAMIC_DISPATCH is a direct call,
// and test_fp_env caught exactly that: lgamma of a subnormal gave inf, sin
// of one gave 0, log1pmx of one gave +0, all through the scalar entry point,
// with the ScalarImpl inlined and then even with it HWY_NOINLINE. So the
// order is pinned, not assumed:
// - Scalar entry points pass each argument through Fence() after the guard
//   is built and the result through Fence() before it is destroyed. Fence is
//   an empty volatile asm on the value: volatile asm keeps its order against
//   the register write, and the data dependence keeps the call between the
//   two. No instruction is emitted.
// - Span entry points pass pointers into memory; the guard's constructor and
//   destructor end and begin with a compiler memory barrier, so the call's
//   loads and stores stay inside.
// Dispatched Impls are also HWY_NOINLINE, which keeps a single-target build's
// code shaped like the dispatched one.
//
// Registers: MXCSR on x86 (DAZ bit 6, FTZ bit 15); FPCR on AArch64 (FZ bit
// 24 flushes inputs and outputs; with FEAT_AFP, FIZ bit 0 flushes inputs
// and AH bit 1 selects the alternate handling, under which FZ flushes only
// outputs; a bit the core lacks reads 0 and is never written). Elsewhere
// (Windows on Arm, other architectures) the guard does nothing and the
// FTZ/DAZ limit in corvus.h still applies.
#pragma once

#include <cstdint>

#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>  // _ReadWriteBarrier
#endif

#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || \
    defined(_M_IX86)
#include <xmmintrin.h>
#define CORVUS_FP_ENV_X86 1
#elif defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
#define CORVUS_FP_ENV_AARCH64 1
#endif

namespace corvus::detail {

#if defined(__GNUC__) || defined(__clang__)
#define CORVUS_FP_ENV_BARRIER() __asm__ __volatile__("" ::: "memory")
#elif defined(_MSC_VER)
#define CORVUS_FP_ENV_BARRIER() _ReadWriteBarrier()
#else
#define CORVUS_FP_ENV_BARRIER() ((void)0)
#endif

// Returns v unchanged, but the compiler must assume an opaque volatile
// operation produced it (see Order above).
inline double Fence(double v) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && defined(CORVUS_FP_ENV_X86)
  __asm__ __volatile__("" : "+x"(v));
#elif (defined(__GNUC__) || defined(__clang__)) && \
    defined(CORVUS_FP_ENV_AARCH64)
  __asm__ __volatile__("" : "+w"(v));
#else
  volatile double t = v;  // MSVC cl: no inline asm on x64
  v = t;
#endif
  return v;
}

#if defined(CORVUS_FP_ENV_X86)
inline constexpr uint64_t kFlushBits = 0x8040;  // FTZ | DAZ
inline uint64_t ReadFpControl() noexcept { return _mm_getcsr(); }
inline void WriteFpControl(uint64_t v) noexcept {
  _mm_setcsr(static_cast<unsigned>(v));
}
#elif defined(CORVUS_FP_ENV_AARCH64)
inline constexpr uint64_t kFlushBits = (uint64_t{1} << 24) | 0x3;  // FZ|AH|FIZ
inline uint64_t ReadFpControl() noexcept {
  uint64_t v;
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(v));
  return v;
}
inline void WriteFpControl(uint64_t v) noexcept {
  __asm__ __volatile__("msr fpcr, %0" : : "r"(v) : "memory");
}
#else
inline constexpr uint64_t kFlushBits = 0;
inline uint64_t ReadFpControl() noexcept { return 0; }
inline void WriteFpControl(uint64_t) noexcept {}
#endif

class FpEnvGuard {
 public:
  FpEnvGuard() noexcept : flush_(ReadFpControl() & kFlushBits) {
    if (flush_ != 0) [[unlikely]]
      WriteFpControl(ReadFpControl() & ~kFlushBits);
    CORVUS_FP_ENV_BARRIER();
  }
  ~FpEnvGuard() {
    CORVUS_FP_ENV_BARRIER();
    if (flush_ != 0) [[unlikely]]
      WriteFpControl(ReadFpControl() | flush_);
  }
  FpEnvGuard(const FpEnvGuard&) = delete;
  FpEnvGuard& operator=(const FpEnvGuard&) = delete;

 private:
  const uint64_t flush_;
};

}  // namespace corvus::detail
