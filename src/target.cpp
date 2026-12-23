// active_target()'s own TU (#8): it shares nothing with any function
// family, so hosting it here means a consumer calling only
// active_target() links this object alone rather than a family TU and
// its coefficient tables (it previously rode in erf.cpp for no reason
// beyond history).

#include "corvus/corvus.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/target.cpp"
#include "hwy/foreach_target.h"

#include "src/ops-inl.h"

HWY_BEFORE_NAMESPACE();
namespace corvus {
namespace HWY_NAMESPACE {
namespace op = ops;

static const char* TargetNameImpl() { return op::TargetName(); }

}  // namespace HWY_NAMESPACE
}  // namespace corvus
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
#include <cstdint>
#include <cstring>

namespace corvus {

HWY_EXPORT(TargetNameImpl);

namespace {

// The Highway target bit compiled into corvus whose name is `name`, or 0.
// HWY_TARGETS here is corvus's compiled set (CORVUS_DISABLED_TARGETS reaches
// it as HWY_DISABLED_TARGETS), so a target the build excluded is not found.
int64_t CompiledTarget(const char* name) {
  for (int64_t t = HWY_TARGETS; t != 0; t &= t - 1) {
    const int64_t bit = t & -t;
    if (std::strcmp(hwy::TargetName(bit), name) == 0) return bit;
  }
  return 0;
}

// The mask last passed to hwy::DisableTargets by limit_target, so a refused
// call can restore it. Not atomic: the contract (corvus.h) forbids calling
// limit_target or clear_target_limit concurrently with any corvus call.
int64_t g_disabled = 0;

// Puts g_disabled in force and resolves dispatch before returning.
// DisableTargets alone leaves dispatch unresolved, and the first call then
// resolves it in two stores: the CPU's unmasked targets, then the masked set
// (Highway 1.4.0, hwy/targets.cc, SupportedTargets). A thread calling corvus
// between the two would run at the best target, so make that first call here,
// where the contract says no other thread is inside corvus.
void ApplyLimit() {
  hwy::DisableTargets(g_disabled);
  (void)active_target();
}

}  // namespace

bool limit_target(const char* name) noexcept {
  if (name == nullptr) return false;
  const int64_t bit = CompiledTarget(name);
  if (bit == 0) return false;
  // Is `bit` runnable on this CPU? SupportedTargets() honours the current
  // DisableTargets mask, so lift it for the question and restore on refusal.
  hwy::DisableTargets(0);
  if ((hwy::SupportedTargets() & bit) == 0) {
    ApplyLimit();
    return false;
  }
  // Highway orders targets best-first by bit value: every bit below `bit`
  // is a better target. Disabling them leaves `bit` the best runnable one.
  // DisableTargets also resets dispatch, so each HWY_DYNAMIC_DISPATCH
  // re-selects on its next call, in every family's translation unit.
  //
  // A later bare hwy::SupportedTargets() undoes this (Highway 1.4.0,
  // hwy/targets.cc): it stores the unmasked CPU targets as the chosen ones
  // and leaves it to its caller to store the masked set it returns.
  // HWY_DYNAMIC_DISPATCH does that; a direct caller does not. The rule for
  // tests and tools is in docs/ENVIRONMENT.md, Build detail.
  g_disabled = bit - 1;
  ApplyLimit();
  return true;
}

// No ApplyLimit: with no mask, the two stores above are the same.
void clear_target_limit() noexcept {
  g_disabled = 0;
  hwy::DisableTargets(0);
}

// The dispatch call stays INSIDE namespace corvus: with a single compiled
// target (the SSE2 cap) Highway collapses HWY_DYNAMIC_DISPATCH to
// N_SSE2::FUNC, and a globally qualified call would then name a namespace
// that does not exist. It compiles at every other tier, so only the cap
// sweep catches it.
const char* active_target() noexcept {
  return HWY_DYNAMIC_DISPATCH(TargetNameImpl)();
}

}  // namespace corvus
#endif  // HWY_ONCE
