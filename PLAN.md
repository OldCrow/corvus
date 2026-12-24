# corvus — Plan / Session State

Detail policy: this file holds STATE — what's decided, what's open, the
next concrete step, and lessons too expensive to re-learn. Full designs,
session narratives, stage ledgers, and measurement play-by-play live in
this file's git history (compacted 2026-08-06, 2026-08-13, 2026-11-02 and
2026-11-27; the 2026-11-02 trim dropped the v1.1.0 order, read it at
`adef4bd`; the 2026-11-27 trim dropped the v1.2.0 order table and the
v1.2.1 per-machine leg narratives, read them at `6d4ddb6`), the GitHub
issues, docs/ACCURACY.md, docs/bench-evidence/, and the kernel/generator
source, which are the official record for finished work. Binding
cross-family engineering rules live in docs/NUMERICAL-DOCTRINE.md, not
here.

## Status [DERIVED] — 2026-11-27

**v1.2.0: released 2026-11-02.** Signed tag `v1.2.0` on `691db43`,
GitHub release published, milestone closed. Rows A1 to D of its issue
order are done; #22 moved to v1.3.0. Nothing is owed for it.

**v1.2.1: released 2026-11-27.** "One value through the span API": a
one-value or short-span call no longer waits on the call before it. No
result moves and the API is unchanged, so it is a patch (VERSIONING.md).
PR #117 merged to `main` as `77bd92b`; signed tag `v1.2.1` on that
commit, signature verified, `check_release_version.py` OK; CI green
there on every job (run 46049888250); GitHub release published;
milestone v1.2.1 closed. corvus has nothing owed for it.
- Validation, at `6940de9`, the last code commit: Z (clang-cl 22.1.3)
  40/40 on AVX3_ZEN4 and the AVX2, SSE4, SSSE3, SSE2 caps,
  `masked_const` PASS; K (AppleClang 15) 40/40 on AVX2 and the SSE4,
  SSSE3, SSE2 caps; M 40/40 on NEON; I (clang 18.1.3) 40/40 on SSE4
  native with SSSE3 and SSE2 from CI's sweep. `span1` passes on every
  tier. The release head passes 40/40 on K from a fresh `-Werror` build;
  the docs pass's comment edits left all 19 library objects
  byte-identical.
- The v1.2.1 bump notes are with libstats and libhmm (Cross-machine
  handshakes below); each library picks up its bump in its own session.

## v1.3.0 — Consumer surface and audit hardening [OPEN, branch `dev/v1.3.0`]

Started 2026-12-21 from `main` at `9f01710`. Milestone 8. A MINOR
release (VERSIONING.md: functions added). What libstats and libhmm need
to adopt corvus, plus guards that hold the 2026-12 audit's IEEE result
(docs/PLACEMENT-SIMD-THREADING-AUDIT.md). **No kernel arithmetic
changes:** a change that would move a result (F5's optional `Round` fix,
say) leaves this milestone or gets its own decision.

**Scope [DECIDED, user, 2026-12-21]**

| Issue | What | Kind |
|---|---|---|
| #110 | scalar entry points for the 19 span-only functions | API (added) |
| #128 | run-time SIMD tier cap (audit F2, libstats S11) | API (added) |
| #129 | `test_edge_paths` guard; `hunt_probe` tier assertion (F3, F4) | tests, tools |
| #130 | FP-environment and sNaN contract in `corvus.h`; NEON-AUDIT.md merge with its corrections; ENVIRONMENT.md contraction note (F5, F8) | docs |
| #131 | configure notices: consumer ISA flags, non-pin Highway (F6, F10) | build |
| #132 | audit coverage gaps: the release's exit validation | validation |
| — | the unreleased dependency floors (Status above) ship here | build |

**Order [DERIVED, proposal]:** #129 first (the guard then protects every
later change; its source is in the audit report §3.4) → #110 and #128
together (one API review: names, `noexcept`, thread-safety wording,
USER-GUIDE examples) → #131, #130 → fleet validation (#132 rides on it)
→ docs pass and release (RELEASING.md).

**Closing criteria** (all must hold before the version bump, RELEASING.md
step 8):
1. #110, #128–#132 and #137 closed on a green CI run of their fix (AGENTS.md), or
   moved off the milestone with the reason on the issue.
2. API review done once for #110 and #128 together; `corvus.h`
   documents each new function's contract (specials, NaN, thread safety);
   USER-GUIDE.md has examples; `claims_check.py` passes.
3. Every new test is in tests/CMakeLists.txt and in `$gates`
   (tools/sweep_tiers.ps1); one that prints a ULP report is also in the
   three ULP-report steps in ci.yml. `target_limit` and `fp_env` print
   none, and CI runs them through ctest.
   No new bench is planned; if one appears it joins the quiet_bench lists.
4. No bound moves and no gate's ULP report changes on any tier: the
   v1.2.1 reports reproduce line for line. Any movement stops the release
   for a decision.
5. Scalar entry points (#110) return the same bits as a span of one on
   every tier, for the edge rows `test_edge_paths` uses.
6. The run-time cap (#128) gives the same bits as the matching capped
   build: the audit showed 0 of 87,927 rows differ on six tiers; re-shown
   on the final code.
7. Fleet validation below complete, each machine's result recorded here
   and in ACCURACY.md's Validation matrix (a v1.3.0 paragraph like
   v1.2.1's), evidence under `docs/bench-evidence/2026-*-v1.3.0/`.
8. #132's checklist: each item done, or moved to a named milestone with
   its reason.
9. Release notes source: this section (surface: #110, #128; build:
   floors, notices; docs: FP environment, sNaN; errata: expected none).
10. Handshakes queued (Cross-machine handshakes): libstats (S11 cap, scalar
    entry points), libhmm.

**What each fleet machine owes [OPEN; refine as the issues land]**

Common to every machine: session-start check (AGENTS.md); Release build
with `CORVUS_WERROR=ON`; `CORVUS_EXPECT_TARGET=<tier> ctest` on the
native tier and every capped tier below it, tier printed; the gate count
is v1.2.1's 40 (41 with `compiler_floor`) plus the new tests.

| Machine | Tiers | Owes beyond the common gates |
|---|---|---|
| **Z** — Ryzen 7 7445HS, Zen 4, Windows, clang-cl | AVX3_ZEN4 native; AVX3_DL, AVX3, AVX2, SSE4, SSSE3, SSE2 capped | Criterion 6 (run-time cap = capped build, all 87,927 rows, every tier); #131's notices checked with `/arch:AVX2` and a non-pin Highway; #132: gather-index range per `GatherIndex` site and DAZ/FTZ sweep over the edge rows, `beta_q_inv` oracle (≤ 6 workers, memory cap), MSVC build flags and edge-row diff (capped at AVX2); optional AVX3_SPR/AVX10_2 under Intel SDE. **Done 2026-12-23, all pass, with the FTZ probe (#137) and `target_limit` (#128)** (Status below). AVX3_SPR and AVX10_2 pass under Intel SDE (emulated). |
| **K** — i7-7820HQ, Kaby Lake, macOS 13, AppleClang 15 | AVX2 native; SSE4, SSSE3, SSE2 capped | **Runbook: `tools/audit/README.md`, "Fleet runbook", steps 0, 1, 3, 4, 5.** `test_edge_paths` at W = 4 is the first real-silicon run of the multi-element tail outside Z; #128 cap AVX2 → SSE4 at run time; #137 FTZ probe and guard timing; note K is below both compiler floors (configure warns, still builds). **Done 2026-12-23, all pass, with one finding on #128** (Status below). |
| **I** — i7-3820QM, Ivy Bridge, Linux, clang 18 and GCC 13.3 | SSE4 native (AVX, no FMA); SSSE3, SSE2 capped | **Runbook: `tools/audit/README.md`, "Fleet runbook", steps 0 to 5.** #137 FTZ probe (both compilers) and guard timing; both compilers, reports identical line for line; #132: GCC `compile_commands.json` flags and an edge-row diff with and without `-ffp-contract=off`; ThreadSanitizer build and the concurrent first-call probe on x86 (`tools/audit/conc_probe.cpp`). **Done 2026-12-23, all pass, with `target_limit` (#128) and #140 on Linux Clang** (Status below). |
| **M** — Mac Mini M1, NEON, AppleClang | NEON native (NEON_BF16 compiled, not runnable) | #132: `tools/audit` steps (README): `edge_probe --tiers=native` on the 87,927 edge rows, hashes against Z's AVX3_ZEN4 (expected identical, as M's own pool was); `test_edge_paths` on NEON (tail path trivial at 2 lanes); #128: which caps exist below NEON at run time. **Done 2026-12-22, all pass** (Status below). |
| **C** — i9-9880H, Coffee Lake, macOS 26, AppleClang 21 (optional) | AVX2 native; SSE4, SSSE3, SSE2 capped | Nothing: no gate waits for it. Ran K's runbook, a full bench pass and K's binaries. **Done 2026-12-23, all pass** (Status below). |
| **CI** | Linux/GCC tier sweep, Apple-silicon NEON, Windows clang-cl, floor jobs | Green on the merge commit; the new tests in its ULP-report steps. |

Not owed in v1.3.0: any timing or quiet sitting (v1.4.0 owns
measurement) except #137's: span-of-one and batch timing, default mode,
before and after the guard, on Z (MXCSR) and M (FPCR), extended to K and I
[DECIDED, user, 2026-12-22: is the FTZ cost the OS, the CPU or the
compiler?], plus each machine's DAZ/FTZ test on its native tier. #110 is
surface, not speed, after v1.2.1 (Milestones below).

**API decisions [DECIDED, user, 2026-12-21]**
- #110: scalar entry points for all 19 span-only functions (`erf`, `erfc`,
  `lgamma`, `erfinv`, `erfcinv`, `lbeta`, `digamma`, `trigamma`, `i0`,
  `i1`, `i0e`, `i1e`, `exp`, `expm1`, `log`, `log1p`, `log1pmx`, `cos`,
  `sin`), `[[nodiscard]] double f(double...) noexcept`, same bits as a
  span of one. Method: #42's dispatched `ScalarImpl` (broadcast, the same
  kernel, lane 0); no narrow-lane kernel in v1.3.0 (a speed change for
  v1.5.0 if wanted). Document the `std::` name hazard for
  `using namespace corvus` callers.
- #128: by target name, `[[nodiscard]] bool limit_target(const char*
  name) noexcept` with the names `active_target()` prints, and
  `void clear_target_limit() noexcept`; unknown or uncompiled name →
  false, nothing changed. No Highway type in the public header. API only:
  no environment variable.

**Not yet known [OPEN]**
- Whether the audit evidence (`build-audit-evidence/`, git-ignored in the
  audit worktree) should be copied into `docs/bench-evidence/` so #132's
  probes are reproducible from the repo, or rewritten as tests.
- Whether `test_edge_paths`'s 12-second run fits CI's per-tier budget on
  every leg, or needs a reduced CI mode.

**Status [DERIVED 2026-12-21]:**
- #129 closed [DERIVED 2026-12-21]: CI run 50842185859 on `f20ca57` green
  on every leg (CI runs on a PR or workflow_dispatch, not on a dev-branch
  push). `tests/test_edge_paths.cpp` (ctest `edge_paths`, and
  `$gates` in sweep_tiers.ps1; like `span1` it is not a ULP-report step)
  widens the audit's 21-value pool with 59 region-spanning finite values
  for unary and binary functions, and adds a whole-pool long span. Z: 42
  of 42 on AVX3_ZEN4 and the AVX3_DL, AVX3, AVX2, SSE4, SSSE3, SSE2 caps,
  tier-asserted, `CORVUS_WERROR=ON`, 0 warnings; the guard takes 10 s
  natively. Built against the audit's seeded defects it fails all three
  (M1 9,234 failures, M2 access violation, M3 825,138) and passes clean.
  `test_span1` now compares NaNs by exact bits (passes on all 7 tiers).
  `hunt_probe` exits 2 on a tier mismatch (stderr only) and
  `tools/hunt/core.py` sets `CORVUS_EXPECT_TARGET` per tier.
- CI headroom [DERIVED 2026-12-21]: under Debug ASan+UBSan `edge_paths`
  took 233 s on run 50842185859 and 175 s on 50849221143 (with #110's
  scalar checks); the Linux job ran 31.5 and 26.7 of its 35 min. Runner
  speed varies; [OPEN] watch it, and give `edge_paths` a reduced
  sanitizer mode if a run passes ~32 min.
- #128 and #110 closed [DERIVED 2026-12-21]: CI run 50849221143 on
  `82419bd` green on every leg, NEON included.
  `limit_target(name)` (src/target.cpp) looks the name up in corvus's own
  compiled `HWY_TARGETS`, refuses it unless `hwy::SupportedTargets()`
  (with any earlier limit lifted) has it, then calls
  `hwy::DisableTargets(bit - 1)`, which disables every better target and
  resets dispatch. Contract in corvus.h: not thread-safe, process-wide,
  shared with any other user of the same Highway library;
  `clear_target_limit()` clears that mask whoever set it. Below the
  baseline there is nothing to clamp to: a name not compiled in is
  refused. `tests/test_target_limit.cpp` (ctest `target_limit`, `$gates`)
  checks the name and cos(1)'s FMA-dependent last bit per accepted tier,
  refusals, and clear. #110: 19 `double f(double...)` overloads through
  `DriveScalarUnary` / `DriveScalarBinary` (lbeta); `test_edge_paths`
  now checks each of the 27 scalar entry points against the span of one
  on every row (a seeded `+ 0.0` in the scalar path fails it, 37
  failures). USER-GUIDE §5 (scalar, `<cmath>` name clash) and §9
  (pinning the tier). Z: 43 of 43 on all 7 tiers, `CORVUS_WERROR=ON`, 0
  warnings. Criterion 6 on Z: the audit's Part 3 probe (1,888,260 cases)
  run under `limit_target` at AVX3_ZEN4, AVX2, SSE4, SSSE3 and SSE2 is
  byte-identical to the compile-time-capped dumps.
- #131 done on the branch [DERIVED 2026-12-21, Z], awaiting CI.
  `corvus_isa_flags` and `corvus_highway_pin_verdict`
  (cmake/ToolchainGuard.cmake, script-tested in `toolchain_guard`, which
  fails on wrong expectations) feed two configure messages in
  CMakeLists.txt, WARNING top-level and NOTICE from a consumer: an ISA
  flag in `CMAKE_CXX_FLAGS[_<CONFIG>]` or the directory's compile options
  (F6), and a system Highway other than `CORVUS_HWY_PIN` (F10). Z: plain
  preset silent; `/arch:AVX2` warns; a stand-in Highway 1.5.0 package
  warns; a consumer's `add_compile_options(/clang:-mavx2)` gets the
  NOTICE. USER-GUIDE §5 and ENVIRONMENT.md updated. The NEON CI leg
  (Homebrew Highway) will warn once Homebrew passes 1.4.0, by design.
- #130 done on the branch [DERIVED 2026-12-21], docs only (corvus.h
  comment-only, confirmed against HEAD with comments stripped). corvus.h's
  common contract now states the signalling-NaN behaviour (bits returned
  unchanged; invalid may still be raised; lbeta the exception) and the FP
  environment (round-to-nearest, masked; flags unspecified; cos/sin on
  SSSE3/SSE2 wrong under directed rounding). ACCURACY.md's sNaN sentence
  corrected; USER-GUIDE §5; ENVIRONMENT.md's contraction check (IR/object
  count; A/B is blind on AppleClang/NEON). NEON-AUDIT.md merged from
  `claude/audit-neon-336e11` with its two corrections and its checklist
  marked. The optional mode-independent `ops::Round` on SSSE3/SSE2 was
  not taken: filed as #135; M's optional Min/Max guard (NEON-AUDIT.md
  checklist 4) filed as #136; both v1.5.0 [DECIDED, user, 2026-12-21].
- #132, Z's items [DERIVED 2026-12-21, Z]. Probes in the scratchpad (`g132/`), not in the repo:
  - Gather index range: CONFIRMED in bounds. `ops::GatherIndex` patched
    in a scratch copy to record the lowest and highest index over ALL
    lanes, masked-off and padding included; the edge probe with all paths
    on 7 tiers (0 path mismatches): every table's last index touched is
    its last element (kErfTable 4,611, kExpTable* and kLogTable* 128,
    kTrigPhTab* 1,001, kLgammaTab 1,947). `kBetaLnFact*` is not reached
    by the edge rows (no min(a, b) in (2.5, 16]); a targeted probe on
    every tier with NaN, inf, huge and negative lanes beside it reads
    indices 2-16 of 17 at all 14 sites. Both callers scrub before
    `ConvertToInt`.
  - DAZ/FTZ over the edge rows, 7 tiers: path identity holds (0
    mismatches); 41,888 differences are f(subnormal as zero), 2,380
    flushed subnormal results. 2,139 more come from normal inputs whose
    intermediates pass through the subnormal range: erf(|x| < 2^-967)
    returns +-0; beta_p_inv/beta_q_inv with a shape at DBL_MIN or near
    DBL_MAX lose most digits (161 + 161 rows per tier); beta_p on SSE
    tiers 6 rows ~1e-8 relative; gamma_p_inv/gamma_q_inv with subnormal
    a return a number where a = 0 is a domain NaN. DAZ/FTZ is outside
    the contract: corvus.h's environment bullet and USER-GUIDE §5 now
    say so; #137 later removed the limit (below).
  - Evidence: probe sources, logs and result TSVs in the git-ignored
    `build-audit-evidence/g132/`.
  - MSVC 19.52 (Ninja, Release): all 19 TUs `/fp:precise`, no `/arch`,
    capped at AVX2 as designed; the edge probe passes path identity on
    AVX2, SSE4, SSSE3, SSE2, and its span-of-one bits equal clang-cl's on
    all 87,927 rows of each.
  - Oracle, beta_p_inv and beta_q_inv, all 4,332 edge rows each, 7 tiers
    (tiers agree on every row): 3 + 10 flagged, all within contract. 8
    are a = b tiny with p or q next to 1/2, the backward regime
    (corvus.h): F(x) within 1 ulp of p or q. 5 have b at or near DBL_MAX
    with q tiny, where the oracle is uncertified and its reference wrong;
    checked against I_x(a, b) = P(a, bx) + O(1/b) at 80 digits, corvus
    is within 0.45 ulp forward (the subnormal one correctly rounded). 54
    + 61 rows stay uncertified (oracle timeout, OverflowError,
    MemoryError).
  - AVX3_SPR / AVX10_2 under Intel SDE 10.17.0 [DERIVED 2026-12-23, Z]:
    39 of 39 test programs, 18 ULP reports identical to AVX3_ZEN4, 87,927
    edge rows with 0 path mismatches and 27 of 27 hashes equal to
    AVX3_ZEN4's, on both. Emulated, so no native-silicon claim. AVX10_2 is
    compiled from Clang 23 or GCC 15.2 on. Evidence:
    `docs/bench-evidence/2026-12-23-sde-v1.3.0/`.
- #131 and #130 closed [DERIVED 2026-12-21]: CI run 50854652043 on
  `8080629` green on every leg (the NEON job re-run after its first
  attempt got no runner).
- M's leg done at `42e62cd` [DERIVED 2026-12-22, M]: evidence
  `docs/bench-evidence/2026-12-21-m1-v1.3.0/`. 44/44 on NEON, `fp_env` ran
  (27 functions, 21,816 rows, 0 failures). Criterion 4: 18 gates, 0
  differ. #132: 87,927 edge rows, 0 path mismatches, all 27 function
  hashes equal Z's AVX3_ZEN4. #128: a NEON build accepts `NEON` only, bits
  equal; `NEON_WITHOUT_AES`, `EMU128` and `SCALAR` are refused, so there
  is no lower tier to limit to. #137's timing: Open items below.
- I's leg done at `2ea73e5` [DERIVED 2026-12-23, I]: evidence
  `docs/bench-evidence/2026-12-22-ivybridge-v1.3.0/`.
  Clang 18.1.3 and GCC 13.3.0 alike, on SSE4 native and the SSSE3, SSE2
  caps: 44/44, 0 warnings, 18 gates 0 differ, 87,927 rows 0 path
  mismatches, 27 of 27 hashes equal Z's; the two compilers' ULP reports are
  identical. GCC: `-ffp-contract=off` on all 19 TUs, and last after a
  consumer's `=fast`, whose edge rows equal the default build's; FMA
  instructions 28,812 in both, 37,283 with the flag deleted. TSan:
  `conc_probe 3000` 0 reports, 0 mismatches.
  Two fixes in `tools/audit`: `edge_probe --tiers=all` ran tiers the CPU
  lacks (SIGILL on I; Highway's test hook skips detection) and now skips
  them; the README runs the TSan probe under `setarch -R`, because GCC 13's
  runtime rejects this kernel's address randomization.
  FTZ on I: `-ffast-math` or `-Ofast` at the LINK step starts the program
  with 0x8040, compile-only does not; a plain program that loads a
  `-ffast-math` shared library starts with it under clang 18 and not under
  GCC 13; new threads inherit; `fesetenv` clears and restores.
  #137's timing: Open items below.
- `tools/audit` configures with an installed Highway [DERIVED 2026-12-22,
  M]: its CMakeLists.txt sets `CMAKE_FIND_PACKAGE_TARGETS_GLOBAL`, which M
  had passed by hand (user-approved), because the imported `hwy::hwy` was
  scoped to corvus's subdirectory. Installed and fetched 1.4.0 both build,
  and both reproduce Z's 27 hashes; the installed build's `edge_probe` is
  byte-identical to the one M's results came from.
- K's leg done at `fd9c966` [DERIVED 2026-12-23, K]: evidence
  `docs/bench-evidence/2026-12-23-kaby-v1.3.0/`. 44/44, 0 warnings, 18 gates
  0 differ on AVX2 and the SSE4, SSSE3, SSE2 caps; 87,927 edge rows, 0 path
  mismatches, 27 of 27 hashes equal Z's on each tier; the SSE tiers' ULP
  reports are identical to I's. SSE2 is not a run-time tier on macOS x86-64
  (AppleClang's baseline is SSSE3), so its rows come from a capped build.
- #128: a bare Highway query cancels the limit [DERIVED 2026-12-23, K;
  documented]. `hwy::SupportedTargets()` stores the unmasked targets as the
  chosen ones (Highway 1.4.0, hwy/targets.cc:811-828); ordinary dispatch in
  other code stores the masked set and keeps the limit. corvus exposes no
  Highway call, so this is mainly a rule for tests and tools
  (ENVIRONMENT.md, src/target.cpp), with a short note in USER-GUIDE §9 for
  programs that also use Highway directly.
- #128: threads that started right after `limit_target()` could run at the
  best tier [fixed on the branch 2026-12-23, K; passes on K, Z and I;
  not owed on M, where NEON has no lower tier]. The limit returned with
  dispatch unresolved, and the first call resolves it in two stores, unmasked then masked, so another thread's
  call between them took the best tier, inside corvus.h's contract. Probe on
  K, limit SSE4, 20,000 rounds: wrong-tier calls in 9,035 rounds at 2 threads
  and 19,315 at 6 (`limit-rerun/limit_race.*`). `limit_target()` now resolves
  dispatch before it returns, on the refusal path too (`ApplyLimit`,
  src/target.cpp). `test_target_limit` has a threaded case, which fails
  without the fix on both paths. No kernel changed. On K: 44 of 44 at AVX2,
  SSE4, SSSE3 and SSE2, 0 warnings; edge-row hashes under a limit equal Z's.
  On Z at `878a53d` [DERIVED 2026-12-23, Z]: 44 of 44 on all 7 tiers, 0
  warnings, 0 wrong rounds; edge rows not re-run, as no kernel changed.
  Evidence: `docs/bench-evidence/2026-12-21-zen4-v1.3.0/target-limit/`.
  On I at `e520e35` [DERIVED 2026-12-23, I]: clang 18 and GCC 13, 44 of 44 at
  SSE4, SSSE3 and SSE2, 0 warnings, 0 wrong rounds. Evidence:
  `docs/bench-evidence/2026-12-22-ivybridge-v1.3.0/target-limit/`.
- Z's v1.3.0 compiler is clang-cl 23.1.7 [DERIVED 2026-12-23, Z]: the audit
  and v1.3.0 records said 22.1.3, but all 17 December build trees were
  configured with 23.1.7. Labels corrected; no result changes. v1.2.1's
  22.1.3 stands: that validation predates the install.
- CI run 51443299942 on `fec44a7`, the race fix included, green on every leg
  [DERIVED 2026-12-23]; the NEON job got a runner on attempt 2. Linux took
  31.4 of its 35 min. The threaded case of `target_limit` has not run on Arm:
  the NEON runner was an M1 without BF16, so it had no lower tier. It runs
  when CI lands on a NEON_BF16 host; the merge does not wait for that, because
  the fix has no architecture-specific code.
- `tools/audit` fixes [DERIVED 2026-12-23, K]: from `daad9e4` until this
  fix, `edge_probe --limit` called `hwy::SupportedTargets()` after setting
  the limit, so on K it ran AVX2 under the SSE4 and SSSE3 names. It now
  queries only for `--tiers=all`, and fails if the tier is not still active
  after its rows (with the call put back, it fails). `fleet_check.sh` takes
  the SSE2 rows from a capped build where the compiler's baseline is above
  SSE2. The whole script gives `ALL PASS` on K at `58482d6`. M's and I's
  step 1 ran before `daad9e4`.
- #132 closed 2026-12-23 [DERIVED]: all seven items done, evidence linked
  on the issue. Uncertified by the oracle: 54 + 61 inverse-beta edge rows.
- #140: the compiler could open another Highway than the one CMake chose
  [DERIVED 2026-12-23, K; closed, fd365b8, merged as e33ecb7 (PR #141), CI
  run 51486653802 green on every job; clang 18 `ctest` passes on I].
  `CPATH` and `-I` beat `-isystem`, and macOS's `c++` shim sets
  `CPATH=/usr/local/include`. The chosen headers now go first (Clang, GNU
  driver) and a version mismatch stops the build (every compiler);
  ENVIRONMENT.md has the detail. No kernel changed. Adds one or two ctest
  entries: `hwy_headers_tripwire`, and `hwy_headers_order` where it applies.
  On K: 46 of 46 fetched, 45 of 45 with Homebrew's 1.4.0, 0 warnings, and
  all 19 library objects byte-identical to `e520e35`'s, so no fleet
  accuracy or timing run is owed again. Clang on Linux is not in CI; on
  I at `11aa608` [DERIVED 2026-12-23, I]: clang 18, 46 of 46 at SSE4, 0
  compiler warnings, all 19 library objects byte-identical to `e520e35`'s.
  Evidence: `docs/bench-evidence/2026-12-22-ivybridge-v1.3.0/highway-headers/`.
- C's leg done at `e520e35` [DERIVED 2026-12-23, C]: evidence
  `docs/bench-evidence/2026-12-23-coffeelake-v1.3.0/`. 44/44, 0 warnings, 18
  gates 0 differ on AVX2 and the SSE4, SSSE3, SSE2 caps; 87,927 edge rows, 0
  path mismatches, 27 of 27 hashes equal Z's; all 72 ULP reports
  byte-identical to K's. The only x86-64 macOS leg above both supported floors.
  At `faceff0` (#140, MacPorts Highway): 46/46 on AVX2, 0 warnings, all 19
  library objects byte-identical to `e520e35`'s.
- Kaby Lake against Coffee Lake, same binaries [DERIVED 2026-12-23, both
  halves]: C / K is 0.79 to 0.85 per bench, libm included, so the machine and
  not the compiler; AppleClang 21 against 15 on C reads 1.00, and v1.3.0
  against v1.2.1 reads 1.00 with either. K's half:
  `docs/bench-evidence/2026-12-23-kaby-packaged-binaries/`. The exception is
  the first item below.
- For v1.4.0, from C [OPEN; none changes a result or holds v1.3.0]:
  - #120 also acts through the stack [DERIVED 2026-12-23, C]: `erf`'s batch
    loop reloads spilled constants right after its gathers, and a slot at page
    offset 0x7c0 delays them. One unchanged binary reads 5.4 or 7.7 ns per
    element by environment size alone; the machine code predicts all 18 slow
    positions of 136, on K's v1.3.0 and v1.2.1 builds. This, not code placement
    (#127), is why K's `bench_erf` read slow on C. AppleClang 21 spills fewer
    constants there, so its build is hardly affected.
  - Consequences [OPEN]: moving constants in the binary cannot remedy #120 by
    itself; a remedy must also keep spilled constants away from the loads after
    a gather, or not gather (#22). A timing run on an affected Intel CPU must
    vary the environment size, or it measures one stack position (#97).
  - #97, #121: the slow mode at spans of 3 and 7 (12 to 15 ns, seen with and
    without #137's guard) is set by stack position too [DERIVED]; which load is
    hit is not traced [OPEN].
  - #120 by machine: C has K's window, same offsets, at another stepping and
    microcode [DERIVED]. I cannot have it: no AVX2, and the SSE4, SSSE3 and
    SSE2 code has no gather [DERIVED]. Z is unknown [OPEN]: its AVX2 and
    AVX-512 targets all gather and reload constants, native AVX3_ZEN4 included,
    so run `tools/audit/gather_probe.cpp` there (whole page, 256-bit and
    512-bit; command in `tools/audit/README.md`). On C it finds the window and
    nothing else, built with AppleClang 21, clang 23 or GCC 15: the window is
    the CPU's, and the compiler only decides what is reloaded. Its 512-bit
    half has not run anywhere yet.
  - K's stack sweep [OPEN]: `tools/audit/stack_sweep.py`, about 5 minutes; the
    command is in `tools/audit/README.md`.
- FTZ by machine [DERIVED 2026-12-23: every machine measured]. The user guide has
  the advice that holds everywhere (USER-GUIDE §5). At the release docs
  pass, this table goes into PERFORMANCE.md with the ranges, and the guide
  gains a snippet for turning the mode off around a loop if every machine
  shows `fesetenv` clearing and restoring it; corvus.h's "as a -ffast-math
  program sets at startup" is then corrected to what was measured.

  | Machine | `-ffast-math` starts with FTZ on? | New thread inherits? | Extra per one-value call, FTZ on |
  |---|---|---|---|
  | M: M1, macOS 27, AppleClang 21 | no | no | 42-79 ns |
  | Z: Zen 4, Windows, clang-cl 23 | no | no | about 2-12 ns |
  | K: Kaby Lake, macOS 13, AppleClang 15 | no | no | about 2-7 ns |
  | C: Coffee Lake, macOS 26, AppleClang 21 | no | no | about 3-4 ns |
  | I: Ivy Bridge, Linux, clang 18 / GCC 13.3 | yes, set at the link step; a `-ffast-math` shared library also sets it under clang 18, not GCC 13 | yes | about 2-7 ns (clang 18) |
- Criteria 4 and 6 on Z, re-run on the code with #137's guard (library at
  `3fd4e6b`) [DERIVED 2026-12-21]: 4 holds again, 7 tiers x 18 gates, 0
  differ. 6 holds over all 87,927 edge rows on all 7 tiers:
  `edge_probe --limit=<tier>` in the uncapped build equals each capped
  build bit for bit, and both match `tools/audit/z_edge_hashes.txt`.
- `tools/audit` fix [DERIVED 2026-12-21]: M must use `af4baca` or later.
  Before it, `edge_probe --tiers=native` evaluated no row on NEON and
  still passed.
- Criterion 4 on Z, first run, before #137 [DERIVED 2026-12-21]: `v1.2.1` (git archive) and `dev/v1.3.0` built at all 7 tiers;
  the 18 ULP-report gates' output identical line for line, exit codes
  too, every tier asserted. Evidence:
  `docs/bench-evidence/2026-12-21-zen4-v1.3.0/`. Criterion 2:
  `claims_check.py` passes (42 claims, 0 failures).
- #132 probes for M and I [DECIDED, user, 2026-12-21]: committed in
  `tools/audit/` (README has each machine's steps): `gen_edges.py`
  (87,927 rows, same file on every machine), `edge_probe.cpp` (now checks
  all 27 scalar entry points), `hash_edges.py`, `conc_probe.cpp`, and Z's
  hashes per tier and function. Z's run: 0 path mismatches on 7 tiers;
  the 4 FMA tiers agree, SSE4/SSSE3/SSE2 differ from them in 8 functions.

**Unreleased: dependency floors [DERIVED 2026-12-13, on `main` via PR
#125, `9e8950b`; CI green there, both floor jobs included].** corvus takes the fleet's two floors
(standards CMAKE-HOUSE-STYLE, decided for libstats v3.0.0):
`cmake/CompilerFloor.cmake` stops configure below the enforced floor and
warns between it and the supported one — AppleClang 15/16, MSVC
19.38/19.44 (replacing the 19.30 fatal guard), GCC 13, Clang and
clang-cl 17, macOS deployment target 13/15 when set, and a warning on a
host below Darwin 24. Tested by the `compiler_floor` ctest (script mode).
CI adds `macos-floor` (macos-15, Xcode 16.0) and `windows-msvc-floor`
(windows-2022, MSVC 19.44), each asserting its compiler.
- Ships with the next release that is needed anyway, not on its own:
  no tag now, so libstats' `corvus-pin-currency` canary stays quiet.
  corvus has no CHANGELOG; this block is the release-notes source
  (RELEASING step 14: "Build: dependency floors"). Raising MSVC's
  enforced floor from 19.30 to 19.38 is the one change a user can feel.
- K (macOS Ventura, AppleClang 15) is now below both supported floors:
  its configure prints two warnings and builds. Its validation runs stay
  valid; they are no longer the supported configuration.

**What v1.2.1 shipped [DERIVED]** (the published notes say the same)
- What changed, all in how a call reaches a kernel (no kernel
  arithmetic):
  1. A span of one element skips the tail: broadcast, kernel, store one
     lane (`src/driver-inl.h`).
  2. The 27 dispatched `Impl` functions take pointers and one length,
     not `std::span` by value.
  3. `ErfcinvVec`'s and `Log1pVec`'s special-value selects sit behind a
     branch.
  4. A tail of 2 to N-1 elements is assembled in registers, with no
     masked load or store; a tail of one element leaves through
     `GetLane` (`0dfe170`).
- Why: two loads that could not be forwarded from the stores they
  overlapped made each short call wait for the one before it (the masked
  tail's load, and under the Windows x64 convention the wrapper's copy
  of a `std::span`); and a merge-masked load of a constant with an empty
  mask took a slow path while its page was unmapped.
- Figures, `main` against the branch, quiet runs, two build trees:
  - Zen 4, Windows (`docs/bench-evidence/2026-11-26-zen4-v1.2.1/`): one
    value through a span, `erfinv` central 64.7 -> 29.3 ns, `erf` 32.9 ->
    15.7, `exp` 35.8 -> 14.4; `erfcinv` 132.0 -> 29.4 one value and
    14.7 -> 3.4 per element in a batch; `log1p` 3.2x.
  - Off Windows the gain is small and at one value: Kaby Lake AVX2
    0.84x to 1.01x (layout-matched, see #120), Ivy Bridge SSE4 0.89x to
    0.98x, M1 NEON 4 to 10% less per call. On NEON the serialisation
    never existed.
- Guards: `tests/test_span1.cpp` (27 span functions; every length 1 to
  9 at every offset equals the same values in a long span, bit for bit)
  and `tests/test_masked_const.cpp` (Windows: a band reads the same with
  the image's pages trimmed and mapped). The suite is 40 tests.
- No bound moved; no API change; errata: none.
- Known and left for v1.3.0: #120 (Kaby Lake: a load after a gather is
  delayed at one page offset) and #121 (the 2-to-3 element tail after a
  full vector, the full-vector load, `bench_span1`'s caller).
- Consumer note: libstats v3.0.0 pins v1.2.1 [DECIDED, user]. Its scalar
  Gaussian and LogNormal quantiles are one `erfcinv` call each (72 ->
  106 ns on Z when it adopted corvus, OldCrow/libstats#156); the effect
  there is not yet measured.

**v1.2.1: what is not known [OPEN]**
- Which change produces the gain off Windows. All three Unix legs gain a
  little at one value and none separates the changes.
- The masked-load cost is shown only on Zen 4 under Windows, its
  mechanism inferred from on/off experiments. About 1,400 loads of the
  same shape remain in the AVX3_ZEN4 functions; `ErfcinvVec` and
  `Log1pVec` are changed. `tests/bench_cold.cpp` flags nothing on the
  branch, which says only that this link exposes no such constant. The
  static count is done [DERIVED]: about 1,850 masked constant loads per
  AVX-512 target on Z (2026-12-21, audit F7, #134). Per kernel file, by K's
  narrower count of merge-masked loads in the AVX3_ZEN4 code (2026-12-23,
  AppleClang 15, 1,191 in all): betainv 304, beta 293, gammainv 235, gamma
  116, lgamma 113, erfinv 67, the rest 63. Whether any of them costs time is
  #97's first lead (v1.4.0); start with beta, gamma and their inverses.
- Whether Linux or macOS has an unmapped-page cost: `bench_cold` runs on
  Windows only, and nobody has written a way to unmap image pages
  elsewhere.
- #97 has three leads, none tested against its evidence: the two above
  and #120. I's `erf` and `exp` short-span cells read at two levels
  between processes on both trees (`main` `erf` n = 7: 76.2, and 95.8
  and 84.8 in two of eight).

**Milestones [DECIDED, user, re-cut 2026-12-21 after the placement
audit].** Order: consumer surface, then measurement, then tuning, so no
speed figure behind a tuning decision carries a placement mode.
- v1.3.0 "Consumer surface and audit hardening": #110 scalar entry
  points, #128 run-time tier cap (both public additions, one API
  review), #129 edge-and-path guard and hunt tier assertion, #130 FP
  environment / sNaN docs and the NEON-AUDIT.md merge, #131 build
  notices, #132 audit coverage gaps (exit validation). Ships the
  dependency floors. No kernel arithmetic changes.
- v1.4.0 "Measurement and placement": #133 bench placement and mandatory
  tier assertion (timing probes T1–T5, Z core-class leg), #97, #127,
  #120 (diagnosis and remedy choice), #96 re-read under fixed layout.
- v1.5.0 "ISA tuning": #121, #111, #22, #134 masked stores (gated on
  T5), #120's remedy, #135 mode-independent `Round` on SSSE3/SSE2, #136
  Min/Max/ConvertTo semantics guard.
- v1.6.0 "von Mises complement": #19 (was v1.4.0).

Superseded cut of 2026-11-26: v1.3.0 "Scalar paths and ISA tuning"
held #110, #111, #22, #97, #120, #121. #110 stays as the scalar entry points' API: after v1.2.1 a
length-1 span costs what a broadcast costs, so what is left is a uniform
surface, not speed. The branch `exp/narrow-lane-scalar` (`23398fa`, not
for merge) stays on origin until #110 is done [DECIDED, user,
2026-11-27]: it holds the only copy of the harness that ran `erfcinv` at
one and two lanes (bit-identical, and little faster; figures on #110).
#19 is a new export with its own unfreeze. Gated work does not roll
between versions: #18, #20, #21, #28, #29, #44 and #95 sit off every
milestone with their trigger on the issue.

**Fourth machine, Ivy Bridge [DERIVED 2026-11-11]** (MacBook Pro 9,1,
i7-3820QM, Linux Mint 22.3, glibc 2.39). It dispatches `SSE4`, so it is
not a new tier: it adds the non-FMA Dekker path at its real cost, a
glibc baseline, and `SSE4` as a native top tier. An uncapped,
tier-asserted ctest run is one of the release validation legs; the quiet
bench re-runs only when the dd path or the table kernels change.
PERFORMANCE.md §15 and ACCURACY.md's validation-leg line are written.
- [OPEN] No capped-`SSE4` ULP report is published (CI prints AVX2 only),
  so the native leg is not diffed against a capped one. A candidate:
  have CI's sweep print the report per tier, or save one from Kaby Lake.
- [OPEN] The Dekker pre-split is unfiled; file it only if a consumer
  reports pre-Haswell hardware.
- Housekeeping on Kaby Lake is done (2026-11-27): no scratch worktree is
  left. What the v1.2.1 investigation's trees held that the repo does
  not (the five-variant tail diff, raw outputs, the padding helpers) is
  in `../corvus-scratch/v1.2.1-kaby-n7/` on that machine, for #120 and
  #121.

## Errata by release (RELEASING.md step 14)

**v1.1.0 errata (release notes, RELEASING step 14) [DERIVED 2026-10-25].**
Each was never met by a release and never enforced by a gate; each has
an "Erratum" paragraph in docs/ACCURACY.md naming its witness.
- gamma_p/gamma_q R4 complement: 0 → 1 ULP (row 12).
- beta_p_inv/beta_q_inv deep-small closed form and subnormal/x = 1 results:
  0 → 1 ULP (row 9).
- lbeta: 0 → 1 ULP relative, 2^-54 → 2^-53 absolute (#76, row 12j).
- beta R2 complement: 0 → 1 ULP (#76 M-9).
- trigamma on (0, 1): CR → 1 ULP; the gate was already 1 (#76 M-8).
- gamma_p_inv/gamma_q_inv deep-small closed form and subnormal/zero results:
  CR → 1 ULP; the gate was already 1 (#76 M-6, L-1).
Disclosed as v1.0.x defects but fixed, bound kept (PATCH-class, list
under notable fixes): the i0/i1/i0e/i1e tail (#52, row 10); erfc's top
subnormal binade (#74, dd G chosen over an erratum). [DERIVED]
Not errata (checked against v1.0.0/v1.0.1, which published 1 ULP; only
dev/v1.1.0 had tightened them to 0): gamma R2 complement (#56 tightened
it; row 12 mislabelled the restatement) and beta's gamma-limit slice
(#54 tightened it; #90 restates it). Nothing to disclose. [DERIVED]

**v1.2.0:** none recorded.

**v1.2.1:** none recorded.

## Cross-machine handshakes [OPEN]

- libstats v3.0.0 pins v1.2.1 [DECIDED, user]; libhmm adopts and spikes
  (libhmm #106) against the same release (standards workplan tasks 2 and
  7; fleet coherence rule). v1.2.1 is tagged (2026-11-27), so the pin
  can ride along with libstats' correctness leg that follows its pool
  fix; a sweep with no row moved is the per-tier proof that no result
  changed. Both libraries' PLAN.md carry the bump note as of 2026-11-27
  (OldCrow/libstats#340 and OldCrow/libhmm#155, both merged).
- libstats #156 (open): its v2.5.0 throughput gate waits on v1.2.0.
  #42's NEON targets (gamma_p ≤ 40, beta_p ≤ 30 ns/el) are out of reach
  under the accuracy contract (gamma's prefactor alone is 29 ns/el on 8
  lanes); told to libstats on #156 (2026-10-29). Re-baselining its gate is
  libstats' decision. libstats also exempts or re-baselines its log
  speedup gate (corvus log stays ~0.7× scalar libm, Decisions).
- libstats #107/#108 and libhmm #99 and the kTrigDMax half of libhmm
  #101 (all open) close against each consumer's corvus swap, citing the
  v0.8.0 consumer cross-validation record on corvus #32.
- libstats #62 (open) decides #20: Hurwitz zeta opens only if libstats
  takes Zipf's closed-form CDF.

## Reach and distribution [discussed 2026-11-03]

Strategy for building a user base (opensource.guide/finding-users). Nothing
is built or filed yet.

**Decided [user]**
- Paper: arXiv first (cs.MS, cross-list math.NA and stat.CO; the user
  already publishes there, no endorsement needed), linked from any site.
  JOSS is nice to have, pursued only once its 2026 scope is met (evidence
  of impact, 6 months of public history, AI disclosure). ACM TOMS is the
  better peer-reviewed venue. Add a Zenodo DOI and CITATION.cff for
  citability.
- C++ first. No per-layer Python bindings (corvus, linalg, rng, libpar
  each bound separately would be a maintenance chore). [DERIVED,
  recommendation] The Python surface follows user concepts: corvus as
  `pylibstats.special`, real NumPy ufuncs (PyUFunc_FromFuncAndData),
  float64 only, GIL released.
- [DERIVED, 2026-11-03] No object-level interop between pylibstats and
  pylibhmm: the peer rule (standards `records/FLEET-DESIGN.md` §2) keeps
  libhmm off libstats, and the hmm+stats bridge (§6) is the only link.
  A Python bridge converts parameters. So separate wheels, each linking
  its own private corvus; the only published corvus Python surface is
  `pylibstats.special`.

**Facts that constrain the plan [DERIVED]**
- GitHub Pages cannot be private on a personal account; refine a site
  locally or in a private repo, publish when ready.
- Tag tarballs come from `git archive`, so `.gitattributes export-ignore`
  decides whether site files ship in releases.
- vcpkg, Conan, conda-forge, Spack and Homebrew build from source, so
  corvus signs no binaries. Homebrew core needs 30 forks, 30 watchers or
  75 stars (225 to self-submit).
- Once libstats links corvus, the pylibstats and pylibhmm wheels contain
  corvus and Highway binaries: NOTICE and Apache-2.0 obligations apply to
  those wheels.

**[OPEN]**
- Whether to build a site at all, and where (Pages from this repo or a
  separate one).
- Accuracy-contract scope for third-party builds (which tiers and
  compilers a port's bound claims cover), Highway version policy for
  ports, MSVC/Windows handling in ports, and the maintenance budget per
  channel.
- Upstream SciPy reports (outward-facing, user's call): erfcinv of the
  smallest subnormal = inf; i0/i1 overflow just below the true
  threshold; gammaln(subnormal) = inf; gammainc with subnormal a;
  polygamma(1, x) costs O(|x|) for x < 0.

**scipy.special comparison [DERIVED, 2026-11-03]** — SciPy 1.18.1 scored
on corvus's reference sets at `b2848d4` with the gate metric, against
corvus's per-function published maximum; about 150 rows cross-checked in
mpmath (no reference off by > 0.5 ULP). Write-up, scripts and outputs:
`../corvus-scratch/scipy-comparison-2026-11-03/` (outside the repo;
REPORT.md). Rerun takes about a minute.
- Parity: exp, log, cos, sin, erf, erfinv, log1p, expm1 (max 1–3 ULP;
  corvus's log1p/expm1 are CR, SciPy's are not).
- SciPy a few ULP worse: i0e/i1e (max 7/11), trigamma (7), erfcinv on
  normal inputs (5).
- SciPy far worse or wrong: erfc tail (moderate-input median 12 ULP, 0
  where the result is subnormal); lgamma and lbeta inf/NaN on subnormal
  arguments; digamma near the negative poles (to 3.5e15 ULP); lbeta
  cancellation (to 1.4e7·2⁻⁵³); gamma_q median 24 ULP; incomplete
  gamma/beta 0 or NaN at extreme parameters; inverses on moderate inputs
  53–59% within corvus's bound (max 1e4–3e5 ULP).
- Limits: the reference sets are adversarial, so full-set percentages
  overstate typical-use error. No speed ratio is supported; SciPy's
  betaincinv averaged ~350 µs/row on these sets, everything else 60 ns–
  5 µs. A speed claim needs a typical-input bench on all three machines.

## Open items

**Audit: IEEE edge cases, placement, SIMD and threading [OPEN; decided,
user, 2026-12-20/21]:** run it in a fresh session with its own subagents,
from the brief [docs/AUDIT-BRIEF-PLACEMENT-SIMD-THREADING.md](docs/AUDIT-BRIEF-PLACEMENT-SIMD-THREADING.md).
It carries the libstats audits' findings (a public `vector_pow` wrong on
four tiers, results changing at size thresholds, 4K aliasing in a corvus
`erf` bench, Z's two core classes, the SIMD cap not reaching corvus). Full
IEEE compliance on every edge case, every target and every size comes
first. Report: `docs/PLACEMENT-SIMD-THREADING-AUDIT.md`.
Split [decided, user, 2026-12-20]: Z runs the brief (x86). On M, a NEON-only
audit runs in parallel, limited to ARM-only items that need no Z harness:
ISA-divergent NaN/±0/out-of-range semantics of `Min`/`Max`/`ConvertTo`/
`GatherIndex` (NEON FMIN/FMAX propagate NaN, FCVTZS maps NaN to 0), FP
contraction under AppleClang arm64, two-lane tails and in-place paths,
and concurrent first dispatch under TSan. Report: `docs/NEON-AUDIT.md`,
merged into Z's report. NEON-only items done 2026-12-20 (worktree branch
`claude/audit-neon-336e11`, report and probes uncommitted): no wrong
result, race or contraction; NaN-semantics differential bit-identical.
Highway 1.4.0 on A64 uses FMINNM/FMAXNM (NaN-ignoring);
NUMERICAL-DOCTRINE.md's masked-lanes rule now says so. The brief's Part 3
tells Z how to dump every x86 tier with M's probe and diff it against
`neon-edge.tsv` (wrapper build verified on M).
Z run done 2026-12-20/21 [DERIVED], report
`docs/PLACEMENT-SIMD-THREADING-AUDIT.md`, NEON-AUDIT.md merged into it:
no wrong result under the documented contract on 7 x86 tiers or NEON.
Part 3: NEON bit-identical to AVX3_ZEN4 and AVX2 on all 16,969 tuples;
SSE4/SSSE3/SSE2 differ on 4 (cos/sin, 1 ulp). Findings F1–F10: bench
placement (Z has two core classes), no run-time tier cap, an
edge-and-path guard (tail path x86-only), hunt tier assertion,
FP-environment and sNaN docs, consumer ISA flags, masked stores (x86-only),
Highway version notice. NEON-AUDIT.md errs on sNaN quieting and on `lbeta`
payload (report §3.5). Key claims re-run by the orchestrator (report's last
section); evidence in `build-audit-evidence/` of the audit worktree
(git-ignored). Fixes filed and scheduled 2026-12-21 [DECIDED, user]: #128–#134 across v1.3.0–v1.5.0 (Milestones above). [OPEN] NEON against Z's edge rows and
the oracle, GCC/MSVC, x86 TSan (report §6); timing T1–T5, M's P/E cores
and Z's core classes need a quiet sitting.

**Open issues** (each carries its trigger and detail):
- #18 erfcx (P2; no filed need).
- #19 von Mises ratio complement 1 − I₁/I₀ in dd (v1.6.0; filed need,
  frontier oracle).
- #20 Hurwitz zeta (conditional on libstats #62).
- #21 exp_dd accuracy bump, betainv κ-horizon 2¹⁸ → 2⁵² (no filed need).
- #22 non-gather x86 variant (v1.5.0; sized by the Kaby C3 leg: the
  table band runs 5.2× slower per element than Zen 4 against 2.9× (zone)
  and 3.6× (Stirling), so a non-gather variant recovers at most 1.5–1.8×
  there; needs a selection mechanism and a new accuracy audit).
  [DERIVED 2026-11-11] Sizing step before any code: cap Kaby Lake to
  `SSE4` and time the table bands against its AVX2 build. The Ivy
  Bridge rows (PERFORMANCE.md §15.3, clang both sides: lgamma table
  0.66×, exp 0.84×, erf 1.13× of Kaby AVX2 per element) support the
  premise but are cross-machine, so silicon is still confounded.
- #28 upstream Highway HWY_BROKEN_MSVC version floor (needs Highway's own
  suite passing under MSVC/AVX-512 first).
- #29 watch GCC PR 126741; re-qualify mingw GCC for AVX2+ when it lands.
- #44 promotion candidates from libstats (the quadrature question is
  answered no, Decisions).
- #95 beta R3 compensated k = 0 S-sum (halves the S error, replay max
  0.69 → 0.33 bracket ulp; costs R3 throughput; the bound holds).
- #96 untraced 1–3% cost on the lgamma zone and lbeta main band after C3,
  same sign on three machines; a record, re-read in v1.4.0 under fixed layout.
- #97 cause of the process-to-process speed modes (v1.4.0; new lead: Z's two core classes, 1.4–1.5×, and an unpinned bench thread).
- #110 scalar code paths for the span-only functions (v1.3.0; libstats
  calls twelve of them one value at a time).
- #111 `lbeta` and `LgammaDiffDd` cost on the non-FMA tier (v1.5.0;
  three questions, no design).
- #120 on Kaby Lake a load after an AVX2 gather is delayed at page
  offset 0x7c0 to 0x7cf, so a gather kernel's one-value cost depends on
  where the linker puts its 8-byte literals: 10 to 30 ns per call, at
  about 3 of 64 positions (v1.4.0 diagnosis, v1.5.0 remedy; three questions: other machines,
  which PERFORMANCE.md Kaby figures are affected, a remedy).
- #121 short spans after v1.2.1 (v1.5.0): the 2-to-3 element tail after
  a full vector is 2 to 8 ns slower than the masked one on AVX2; the
  full-vector load still waits on the caller's stores (about 30 ns on
  `erfinv`); `bench_span1`'s write loop is a `memcpy` call on AppleClang.
- #127 JCC-erratum placement sensitivity of the span kernels (v1.4.0; T3).
- #128 run-time SIMD tier cap (v1.3.0; audit F2, libstats S11).
- #129 edge-and-path guard and hunt tier assertion (v1.3.0; audit F3, F4).
- #130 FP-environment and sNaN docs, NEON-AUDIT.md merge (v1.3.0; F5, F8).
- #131 build notices: consumer ISA flags, non-pin Highway (v1.3.0; F6, F10).
- #132 audit coverage gaps, v1.3.0's exit validation.
- #133 bench placement control, mandatory tier assertion (v1.4.0; F1, F9).
- #137 on Z [DERIVED 2026-12-21]:
  guard in `src/fp_env.h`, in all 54 entry points. A first version relied
  on the call being opaque; the SSE2 cap's `test_fp_env` failed (30 rows,
  scalar path: lgamma of a subnormal gave inf, sin 0), because a
  single-target build calls the Impl directly and the compiler moved
  arithmetic across the MXCSR write, even with the Impl `HWY_NOINLINE`.
  Fixed with `Fence()` (empty volatile asm) on scalar arguments and
  results and a compiler barrier in the guard. Then: 44/44 on all 7 tiers
  (`test_fp_env` 0 failures; 9,058 with the guard disabled); the DAZ
  sweep's 87,927 rows x 7 tiers identical to the default-mode results.
  Timing (quiet, 3 rounds): default mode 0.5-2.5 ns a call, batches
  unchanged; FTZ on about 10-12 ns more a call. Evidence:
  `docs/bench-evidence/2026-12-21-zen4-v1.3.0/fp-env-guard/`.
- #137 closed [DERIVED 2026-12-21]: CI run 50928230049 on `af4baca`, all
  jobs green. M [DERIVED 2026-12-22]: `test_fp_env` passes on NEON (FPCR
  path); timing (quiet, 3 rounds): default mode at most 1.2 ns a call,
  batches unchanged; FTZ on about 42-79 ns more a call (Zen 4: 10-12), so
  a single `erf` or `exp` call costs 6-8 times as much there. Evidence:
  `docs/bench-evidence/2026-12-21-m1-v1.3.0/fp-env-guard/`.
  I [DERIVED 2026-12-23]: timing (quiet, 3 rounds, two sittings): default
  mode 0.4-4.2 ns per one-value call pinned and warmed, batches unchanged;
  FTZ on about 2-7 ns more. Evidence:
  `docs/bench-evidence/2026-12-22-ivybridge-v1.3.0/clang/fp-env-guard/`.
- #137 FTZ/DAZ: conditional save/clear/restore of MXCSR/FPCR at dispatch
  entry, measured [DECIDED, user, 2026-12-21: pulled into v1.3.0, so the
  pinned release libstats and libhmm adopt is correct in `-ffast-math`
  processes; v1.3.0 stays the consumers' pin, v1.4.0 and v1.5.0 are drop-in
  bumps (no API change planned)].
- #134 masked stores into kernel state, x86 (v1.5.0; F7, gated on T5).
- #135 `cos`/`sin` under directed rounding on SSSE3/SSE2: a
  mode-independent `ops::Round` (v1.5.0; F5(a), optional in #130).
- #136 guard against kernels that depend on ISA-specific `Min`/`Max`/
  `ConvertTo` semantics (v1.5.0; NEON-AUDIT.md checklist 4).

**Unfiled, still open** (recorded only in closed #82 or here):
- [OPEN] Four kernel routes neither reached nor argued unreachable, each
  with a `// ROUTE-OPEN:` comment: gammainv/newton/floor,
  gammainv/bracket/cap, betainv/seed/none, betainv/special/nonfinite_log.
  Deciding one means proving and deleting the branch (a kernel change,
  so a fix row) or keeping it with a written guard rationale.
- [OPEN] Run the route census in CI; it needs a census build leg (about
  one extra configure).
- [OPEN] Oracle gaps: `beta_inv_root` fails at extreme tiny pairs (a, b ~
  1e-94/1e-189, root within e^-1e131 of 1); beta inverses off the median
  with shapes ≥ 1e100 (gigabytes per row; the cross stratum stops at
  1e15); both shapes tiny (I_x flat; the two forms agreed on a wrong
  root, so the cross stratum excludes max(a, b) ≤ 1e-20).
- [OPEN] exp's ExpDdVec still rounds twice into subnormals: its
  documented 0.75-ulp design bound. A candidate only.
- [OPEN] LogDd(Dd) pays a Div even for x.lo = 0; a double-only LogDdAny
  would speed every consumer's fall-back. Touches lgamma/gamma/beta.
- [OPEN] Rare-path regions are not audited for plain HWY_NOINLINE (the
  2026-10-30 outlining audit covered hot regions); MSVC runtime cost of
  the outlining split is unmeasured.
- [OPEN] Size drift to watch, not refactor (2026-10-10 sweep): BetaVec
  (511 lines) and BetaInvForward (413) exceed the 400-line tripwire;
  BesselSeriesS (10) and GammaInvConsider (11) exceed 8 parameters.
- [OPEN] AGENTS.md is 8.8 KB (155 lines, after the 2026-12-04 reduction
  from 10.4 KB) against the ~4 KB core budget (Decisions). What remains
  is the reading map and the non-negotiables; trim further or re-budget.
- [OPEN] `gen_betainv_reference.status()` appends to an old scratchpad
  file outside the repo.
- [DEFERRED until the CMake minimum reaches 3.28, user 2026-10-11] Add
  `EXCLUDE_FROM_ALL` to the Highway `FetchContent_Declare` so MSVC stops
  building `hwy_test`/`hwy_list_targets` (CI minutes, half the D9025
  warnings; benign). Do not raise the minimum (3.25) for this alone; then
  check `hwy`/`hwy_contrib` still build and install gating is unchanged.
- [WATCH, 2026-07-29] Ryzen box: two GPU-stack bugchecks traced to a
  half-committed NVIDIA driver install, clean since the DDU reinstall.
  Recurrence on the clean stack points at VRAM/hardware.
- [ILLUSTRATIVE] Possible future consumers: a C++ port of
  multi-agent_sim (batch distance/trig), zeekhmm training pipelines.

## Decisions

**Project shape**
- Name corvus, namespace `corvus::`. Scope: statistical special functions
  plus the elementary family (exp/expm1/log/log1p/log1pmx/cos/sin).
- Backend: Highway behind `src/ops-inl.h`; public API std-only.
  std::simd migration = facade reimplementation, deferred until
  implementations mature (mid-2026: GCC 16 partial, no libc++).
- Dependencies: find_package(hwy) preferred, FetchContent fallback pinned
  to the audited 1.4.0 (bump only with revalidation). Static lib, PIC,
  MIT, clean-room only. Deferred deliberately: LTO/IPO (profile first),
  shared lib (no demand).
- Install: `cmake --install` requires a system Highway
  (find_package(hwy 1.4)); FetchContent builds are build-tree only; no
  bundling, no nested install (keeps source tags free of the NOTICE
  obligation). Distribution is source-only (RELEASING.md). Every v-tag
  gets a GitHub Release object; protect-tags makes v* tags immutable.
- Platform tiers: Tier 1 (accuracy-audited on silicon) = NEON (M1, CI;
  covers NEON_BF16, verified on CI 41149000287), AVX-512/AVX2/SSE family
  (Zen 4 native + capping), AVX2 (Kaby Lake). Tier 2 (compiles,
  unaudited) = SVE and anything else Highway emits.
- Doc policy [2026-08-09, user]: compact always-read AGENTS.md core
  (~4 KB) plus on-demand references carved by when they are needed
  (ENVIRONMENT.md, NUMERICAL-DOCTRINE.md). Resist growth in the core.
- Comment archaeology test [ratified 2026-08-13]: a comment survives only
  if it states a constraint, bound, derivation or hazard the code cannot
  show; who found it, when, and what it measured before the fix go.
  Rewrite, don't delete — keep each site's math half.
- Conventions, the FP-contraction rule, the Windows toolchain rule, the
  outlining split, public naming (#34) and the four gating lists:
  AGENTS.md. Bounds are contractual floors, errata clause: VERSIONING.md.
  Twin-drift, FLOOR and oracle-trust rules: NUMERICAL-DOCTRINE.md.
- Reassess the outlining split entirely if MSVC becomes properly
  supportable under Highway, AVX-512 dispatch included [user] (AGENTS.md
  points here).

**Process**
- Milestones: gated work stays off every milestone with its trigger on
  the issue; it does not roll between versions [2026-11-01, user].
- Acceptance rule for performance work: bounds, not bits [2026-10-29,
  user]. Every ULP gate green on every tier, no published bound moves,
  AND per region the real maximum on every runnable tier rises by no more
  than tie noise (0.01 ulp); a routed hunt at the conditioning corners;
  the error mechanism stated at the definition site. A rise is
  stop-and-ask, not a re-pin. Lane-mix determinism is unchanged.
- A same-sign sub-spread bench reading gets an issue only when a further
  machine reproduces it [2026-10-30 rule; applied as #96].
- Oracle memory guard [2026-10-25, user]: `refgen_common.cap_process_memory`
  caps each oracle worker (default 1024 MB, `CORVUS_ORACLE_WORKER_MB`) and
  `core.plan_workers` sizes pools to free memory minus MIN_FREE_MB. Ad-hoc
  sweeps use the same initializer, never a bare Pool.
- Pipeline template (new families): probe → design → G1 generator/data →
  G2 oracle/references → G3 kernel + tests → G4 gate pinning + tier
  ladder → G5 docs. Takeover from delegated work is a judgment call
  (churn or local-fix myopia), not a counter [2026-08-08, user].
- CI [2026-10-11, user]: CI workflow changes land on `main` first
  (`workflow_dispatch` works only once the trigger is on `main`), then
  cherry-pick to the dev branch; dev branches without a PR run CI via
  `gh workflow run ci.yml --ref <branch>`. The Windows job builds
  clang-cl capped at AVX2 and tier-asserted besides MSVC. The sanitizer
  step builds Debug at -O1 [2026-10-25, user]. The macOS job builds native
  (gates unasserted, logs `FEAT_BF16`) and `(HWY_NEON-1)`-capped
  (asserted NEON gates and the ULP report).
- Release split precedent [2026-10-20]: a correctness release is measured
  and tagged before bit-changing performance work, so each speedup's
  accuracy check is one diff against a tagged, guarded baseline.

**Performance decisions that close a question**
- log stays at ~0.7× scalar libm [2026-10-11, user]. A correctly rounded
  log on this structure cannot reach 1.5× libm (exact r, the error-free
  assembly and the rounding test are ~45 of ~60 ops; the fall-back's cost
  forbids a looser window). The 129-slot log table is closed (~6% at best).
  A non-CR opt-in log entry point was considered and not taken.
- #43 [2026-10-10, user]: no libstats exp/log import (it would loosen a
  validated bound, MAJOR); corvus got its own CR fast paths instead. What
  did NOT help, so nobody re-tries it: paired-load gather for erf
  (Highway's NEON GatherIndex is fine); Estrin for log's series; a chunked
  driver keeping the fall-back call out of the hot loop, or inlining the
  fall-back (the cost was the rounding test's own ~10 ops); HWY_LIKELY on
  the skip branch. DriveUnary runs two vectors per iteration on 2-lane
  targets only.
- #42 [2026-10-29, user]: lever 1 is gated per lane (deep CF steps in
  double, last 16 in dd, only where F < 16; F reaches ~2^43 in R2, so a
  fixed split errs by ~F·2^-53). Lever 2 (per-lane late start) dropped:
  gamma R2 needs all 44 steps below x ~ 5. #44 answered no: a dd
  quadrature node costs ~10 ns/el on AVX3_ZEN4, 24 nodes ~251 ns/el
  against gamma R2's whole CF at 26.
- #31: the Estrin zone leg was retired [2026-08-31] — the Horner is not
  the zone's dominant cost on any machine.
- Broadcast (constant-argument) overloads: libstats fills spans on its
  side [2026-09-29, user]. File one only if libstats measures the fill.
- libhmm consumes transcendentals in-register; corvus offers no
  register-level entry point by design (it would contradict the std-only
  public surface). No corvus-side work proposed.

**CI and tooling [2026-11-11]** (rules and incidents: CI House Style §1, §6, §8)
- Runner labels all float on `*-latest`; nothing is pinned.
- The canary runs weekly (Monday 03:45 UTC). A `canary-report` job opens
  a "Canary failed" issue, or comments on the open one (#103).
- Pre-commit is the formatting and hygiene gate (#104): the `precommit` CI
  job runs every hook on all files; the local hook is opt-in per clone
  (`python -m pre_commit install`). Dependabot updates the hook revs.
- `.clang-format` is Google base, 2-space, 80 columns, chosen because the
  code already matched it (about 1,800 changed lines against about 15,900
  for either sibling style). Includes are not sorted (order is
  load-bearing around `hwy/foreach_target.h`); comments are not reflowed.
  `examples/` overrides the indent to 4.
- Coefficient and test-vector tables sit inside `// clang-format off/on`
  (15 pairs, 10 files): clang-format rewrites a braced table to one
  element per line. New tables need the same guard.
- Generated data (`src/*_data.*`), `tests/data/` and
  `docs/bench-evidence/` are excluded from every hook.
- The reformat is `b839820`, listed in `.git-blame-ignore-revs`.

## Lessons too expensive to re-learn

- Reference sets prove the grid, not the domain: every 2026-10-10 hunt
  defect sat in a band the generators never sampled, often because the
  generator shared the kernel's formula (#54) or capped its own
  self-check (#61).
- One clean oracle row never refutes a band claim; re-check across the
  band. A derivation comment is a claim to test, not evidence (#52, #56
  bounds were never achievable by their method).
- Any huge-N oracle must budget the loggamma cancellation or check at
  doubled dps (#65 was a dps-60 oracle artefact).
- Store probe oracle roots with `mp.nstr(v, 40)`, never `str(mpf)`
  (15 digits read as 10–30 ulp "failures" in #88's sweep).
- A/B builds restored with Copy-Item keep the old mtime, so ninja skips
  the rebuild; hash-check both binaries (C1's first A/B measured a stale
  build).
- An integer-ULP gate fails only when real error passes B + 0.5; real-error
  gates per region and tier class (`tests/data/real_pins.txt`) are what
  see a margin erode (#82 T1).
- A speed claim about the library comes from a program that links only
  the library, built in its own tree. v1.2.1 began with three wrong
  conclusions from a harness that compiled its own kernel copy, and from
  a restored file whose old timestamp skipped the rebuild
  (OldCrow/standards, PERFORMANCE-MEASUREMENT.md).
- Two trees of the same kernel can differ by 10 to 30 ns a call on Kaby
  Lake because of where each link put one literal (#120). Before
  believing a before-and-after on a gather kernel there, shift one
  tree's constants 64 bytes and see whether the difference survives
  (`docs/bench-evidence/2026-11-26-kaby-v1.2.1/n7/`).
- Read the bench's own disassembly. `bench_span1`'s "write n values"
  loop was a `memcpy` call, so two machines' short-span tables measured
  a caller nobody meant (#121).
- The first cells a process measures read high: 5 to 12% on Kaby Lake,
  and on Linux under `schedutil` a whole first band until the core is
  warmed for 2 s. Warm first, or do not compare a first cell with a
  later one.

## Shipped families — what would be expensive to re-derive

Measured bounds, per-tier cells and method: docs/ACCURACY.md. Math:
kernel derivation blocks at the definition sites. Below: design choices
and bugs worth not re-learning.

### erf + erfc
erf: table + local Taylor (clean-room port of libstats vector_erf_neon
through the facade). erfc: core reuses the erf table via compensated
1 ∓ erf assembly; tail e^{−a²}·G(1/a)/a on exp_dd. The shared erf series
must meet erfc's RELATIVE precision near a = 6, not erf's absolute one.
The MulSub/no-FMA exact-residual hazard created ops::SquareLow's
capability guard.

### exp_dd + log_dd
- exp_dd returns mantissa + exponent (ExpDdFrac + ScaleTwo): consumers
  fold factors in first and power-of-two scaling lands LAST, which keeps
  subnormal results at one rounding. Every later family uses it.
- log_dd's mantissa is centred on 1; the slots adjacent to m = 1 carry
  R = 1, L = 0 exactly — no special case at x = 1.
- An exact dd pair is not necessarily NORMALIZED: (p−1, p_lo) had |lo|
  up to 2^-53 against hi ~ 2^-8; fix is one TwoSum (not Fast2Sum — r
  crosses zero). The gate caught it; reading the code did not.

### lgamma
Masked fixed-step DOWNWARD recurrence (x − k exact; down lands every lane
in one polynomial), Stirling at X0 = 8, sinpi reflection via
Γ(1−x) = −x·Γ(−x) (−x exact where 1 − x is not). π/|sinπx| is never
formed (overflows at poles); sinc factoring cancels π analytically.
lgamma(1) needs an explicit +0.0. ops::ProdLow's non-FMA Dekker split
overflows for |a| > 2^996; Stirling groups x·(log x − 1) − log(x)/2,
never (x − ½)·log x. Since #31: a table band on (5/2, 8) (h = 1/32,
degree 8, 15.6 KB, 11 gathers per vector) and a single reflection log.

### erfinv / erfcinv
Central direct dd-lead polynomial (κ ≈ 1: a Newton would pass erf's
error straight through); tail seed + ONE dd Halley step, log-space in
the far tail. Four bugs, all "an identity exact in general is wrong at
one distinguished point": ErfcCoreDd clamp at exactly 6.0; (−0)+(+0) = +0
needing a trailing CopySign; `Neg(z − 1)` vs `Sub(1, z)` at z = 1; the
oracle's own guess at s = 1. HalleyMid's possibly-NaN x0 into a gather is
the origin of the masked-lane scrub rule.

### Incomplete gamma P/Q
Region map (λ = x/a, a_T = 20): R1 series-P; R2 CF-Q BACKWARD fixed depth
44 (forward Lentz was 24 ULP worst and false-converges); R3 Temme on
λ ∈ [½, 2] (clean-room c_k(η) by Vandermonde solve in 1/a); R4 small-a
Q-direct via Expm1Dd. Small side computed directly, 1 ⊖ dd complements.
Freeze masks must SELECT the accumulator, never add zero (DdAddD
renormalizes). Oracle traps: compute the small side directly in the
oracle too; mpmath's lower gammainc hangs near the ridge for large a —
exact-asymptotic oracle above a = 1e4.

### Incomplete beta P/Q
Architecture, routing order, prefactor identities and pinned constants
are documented in src/beta-inl.h and src/beta_data.h. Six oracle defect
classes against zero kernel defects in adjudication — the origin of the
oracle-trust doctrine: (a) truncation at ambient dps (mp.mpf() on an mpf
re-rounds; carry exact complements, never recompute); (b) component
budgets voided by downstream cancellation; (c) mp.quad returns √eps noise
when the integral sits below working epsilon (normalize by peak
log-magnitude); (d) false saturation certificates from collapsed
complements; (e) mpmath betainc returns internally consistent garbage in
the gamma-limit corner (layered dps cannot catch it); (f) small-side-direct
applies to the oracle too. tools/verify_beta_reference.py is the
independent harness, with its adjudicated rows baked in as negative
controls. Never default-construct vector-member structs (implicit ctors
instantiate outside the per-target attribute region; bf16 CI).
Tooling: set mp.dps inside every computation layer (worker,
subprocess-send, subprocess-parse); probe with exact hex, never
display-rounded values; Windows multiprocessing needs `__main__` guards.

### digamma / trigamma
digamma: relative metric where |ψ| ≥ 1, 2^-53-class ABSOLUTE inside the
per-zero bands (near-relative at the negative zeros would need
2^-104-class fits — rejected on cost). trigamma: all-relative (no zeros);
every pole is a double pole → +inf; direct-form Bernoulli asymptotic
(log-free); fl(1/x) alone above 2^89. The edge-refined bit-stepped replay
rule (NUMERICAL-DOCTRINE.md) comes from trigamma's zone fit.

### gamma_p_inv / gamma_q_inv
Solve against the small side s = min(p, 1−p) (exact Sterbenz flip on the
INPUT). Logit-Newton objective m = lnP − lnQ (monotone, continuous at the
median; both alternatives fail measurably). Tri-candidate seeds at all a,
selected per lane by forward residual; partition by (side, λ-regime),
never by a alone. Since #48: a bracketed Newton phase in log x (rtsafe
rule) between seed selection and the three safeguarded steps. Huge-a
beyond-resolution (a ≳ 3e34, κ → 0) is a test stratum, not a branch.
Oracle: per-row bracket certification at layered dps.

### beta_p_inv / beta_q_inv
The gammainv pipeline generalized; each re-derivation is marked
[TRANSFER SITE] in src/betainv-inl.h. The output orientation swap is
decided by a definitive median probe (forward at y = 1/2), with a logit
tie band (#55). Log-space forward reproducing beta's router (log of an
assembled subnormal is quantized and flat-spots the residual). Five seed
families; candidacy is judged by residual, never domain heuristics.
Contract split at κ = 2¹⁸ (exp_dd's budget through ln(1−u)): y-ULP below,
backward error above, gated non-circularly by
`tests/data/betainv_backward_reference.txt` (#60). Driving shipped
generator machinery at out-of-domain points can silently misroute; any
reuse must guard routes.

### i0 / i1 / i0e / i1e
Even/odd in x, one table both signs (CopySign last — dd Fast2Sum can turn
−0 into +0). Series in q = x²/4 below 8 (exact q via TwoProd + first-order
q_lo correction), tail Chebyshev in 1/x above, ÷√(2πx) in dd with exact
prescale. No log_i0 export (log(i0e) + x composes at < 1 ulp for x ≳ 2);
no recurrence helper (von Mises CDF: Miller backward recurrence on
scaled values, recipe given to libstats #51). The non-FMA replay rule
(NUMERICAL-DOCTRINE.md) comes from this family's G4 sweep.

### lbeta
lbeta = LgammaPosDd(min) − LgammaDiffDd(max, min), one rounding; big band
(min > 2^990) by grouped Stirling difference on prescaled operands.
Relative where |ln B| ≥ 1, absolute near the zero manifold through
(1, 1). Since #80 part 2: lbeta(1, x) = −ln x from one log behind an
AllFalse skip. Bugs worth remembering: big-band overflow NaN through
TwoSum's inf−inf algebra; the main-band scrub must clamp ONLY min (the
smoke symmetry check is blind to symmetric corruption); an ungated
hi == 0 ∧ lo == 0 oracle "agreement" shortcut let cancellation zero both
dps tiers identically.
