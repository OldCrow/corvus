# corvus — Plan / Session State

Detail policy: this file holds STATE — what's decided, what's open, the
next concrete step, and lessons too expensive to re-learn. Full designs,
session narratives, stage ledgers, and measurement play-by-play live in
this file's git history (compacted 2026-08-06, 2026-08-13, 2026-11-02,
2026-11-27 and 2026-12-23; the 2026-11-02 trim dropped the v1.1.0 order, read it at
`adef4bd`; the 2026-11-27 trim dropped the v1.2.0 order table and the
v1.2.1 per-machine leg narratives, read them at `6d4ddb6`; the 2026-12-23
trim dropped the v1.3.0 per-issue and per-machine notes and the v1.2.1
summary, read them at `750b9dc`), the GitHub
issues, docs/ACCURACY.md, docs/bench-evidence/, and the kernel/generator
source, which are the official record for finished work. Binding
cross-family engineering rules live in docs/NUMERICAL-DOCTRINE.md, not
here.

## Status [DERIVED] — 2026-12-23

**v1.2.0** (2026-11-02, `691db43`) and **v1.2.1** (2026-11-27, `77bd92b`)
are released, tagged and closed; nothing is owed for either.

**v1.3.0 is ready for the release workflow**, on `dev/v1.3.0`: every issue
is closed, every fleet machine has passed and the docs pass is done.
On 2026-12-24 ACCURACY.md and PERFORMANCE.md were shortened and laid out per
function and per effect; their history is in `docs/bench-evidence/`
(ACCURACY-HISTORY.md, PERFORMANCE-LEDGER-v1.2.0.md). The maintainer notes open by
saying so. #133 to #136 link to the removed audit reports at `becdec8`.

## v1.3.0 — Consumer surface and audit hardening [OPEN, branch `dev/v1.3.0`]

Milestone 8, a MINOR release (VERSIONING.md: functions added). What libstats
and libhmm need to adopt corvus, plus guards that hold the 2026-12 audit's
IEEE result (reports in git at `becdec8`). No kernel arithmetic
changed.

**Next: the release workflow** (RELEASING.md step 7 onwards) [OPEN]
- Put #140 on milestone v1.3.0: it is closed but carries no milestone.
- Merge `main` into the branch (Dependabot's clang-format and actionlint
  bumps, C's fleet-table row), then PR to `main`. That merge's CI is
  the first run of this branch's code under clang-format 23.1.8.
- Version bump, fresh build and full ctest, signed tag, GitHub release,
  close the milestone, handshakes below.

**Closing criteria [DERIVED 2026-12-23]:** met, except that the release notes
are a draft and the handshakes wait for the tag.
- Issues #110, #128 to #132, #137 and #140 closed, each on a green CI run.
- Fleet: Z, K, C, M and I pass on every tier they run. ACCURACY.md's v1.3.0
  paragraph has the tiers and compilers; the evidence is in
  `docs/bench-evidence/2026-12-2*-v1.3.0/`. AVX3_SPR and AVX10_2 pass under
  Intel SDE, emulated, so they carry no claim.
- No bound moved, and every ULP report equals v1.2.1's line for line.
- A run-time limit gives a capped build's bits: 87,927 edge rows, Z's 7 tiers.
- `claims_check.py` passes.

**API decisions [DECIDED, user, 2026-12-21]**
- #110: a scalar entry point for each of the 19 functions that had only the
  span form, with the same bits as a span of one. No narrow-lane kernel in
  v1.3.0 (a speed change for v1.5.0 if wanted).
- #128: the tier is limited by target name, with no Highway type in the
  public header and no environment variable.
- #137: the flush-to-zero guard was pulled into v1.3.0 so that the release
  libstats and libhmm pin is correct in `-ffast-math` processes. v1.4.0 and
  v1.5.0 are drop-in bumps (no API change planned).

**Known and not blocking [OPEN]**
- `target_limit`'s threaded case has not run on Arm: it needs a NEON_BF16
  host, which CI gets only sometimes. The fix it guards has no
  architecture-specific code.
- The Linux CI job has a 35-minute limit and has taken 19 to 32, most of the
  spread in `edge_paths` under the sanitizers. Give that test a reduced
  sanitizer mode if a run passes about 32.
- 54 + 61 inverse-beta edge rows are uncertified by the oracle (timeout or
  overflow).

**Release notes [DECIDED, user, 2026-12-24: text approved; publish with the tag]**

> **corvus v1.3.0: every function takes a single value, and flush-to-zero no
> longer changes a result.** No accuracy bound changes, and every ULP report
> equals v1.2.1's on every tier.
>
> *Added*
> - A `double f(double...)` form for the 19 functions that had only spans:
>   `erf`, `erfc`, `erfinv`, `erfcinv`, `lgamma`, `lbeta`, `digamma`,
>   `trigamma`, `i0`, `i1`, `i0e`, `i1e`, `exp`, `expm1`, `log`, `log1p`,
>   `log1pmx`, `cos`, `sin`. All 27 functions now have both forms, with the
>   same bits (#110).
> - `limit_target(name)` and `clear_target_limit()`: hold dispatch to a lower
>   SIMD tier at run time, with the bits of a build capped to that tier. Set
>   the limit while no other thread is inside corvus (#128).
>
> *Fixed*
> - Results are correct when the calling thread has flush-to-zero or
>   denormals-are-zero on, as a Linux program linked with `-ffast-math` does
>   from the start. Before, some tiny or extreme arguments returned wrong
>   values: `erf` of |x| < 2^-967 returned 0. Each call turns the mode off
>   and restores it, for a few ns per call in the default mode; batches are
>   unchanged. It covers x86, and AArch64 with GCC or Clang (#137).
> - The build compiles against the Highway that CMake chose. Another copy on
>   `CPATH` or `-I` could replace it; a version mismatch now stops the build
>   (#140).
>
> *Build*
> - Compiler and platform floors, supported / enforced: AppleClang 16 / 15,
>   MSVC 19.44 / 19.38 (enforced was 19.30), GCC 13, Clang and clang-cl 17,
>   macOS 15 / 13. Below the enforced floor configure stops; below the
>   supported one it warns.
> - Configure names an inherited `-march` or `/arch` flag that raises the CPU
>   baseline, and a system Highway other than the audited 1.4.0 (#131).
>
> *Documentation*
> - PERFORMANCE.md is rewritten: costs per region and per single call on five
>   machines, and what moves a timing. Correction: it said v1.2.1 changed no
>   array figure, but `erfcinv` on Zen 4 under Windows became up to 4 times
>   faster.
> - The floating-point environment and signalling-NaN contracts are written
>   down. Correction: corvus returns a signalling NaN unchanged but does raise
>   invalid; ACCURACY.md said it did not (#130).
>
> *Source compatibility.* Each name is now an overload set. Code that takes a
> function's address without its type, or calls `erf(x)` unqualified after
> `using namespace corvus`, may need the form named (USER-GUIDE §5).
>
> *Errata:* none.

**For v1.4.0, from C [OPEN; none changes a result]**
- #120 is on Coffee Lake too, at the same page offsets, and also acts through
  the stack: `erf`'s batch loop reloads spilled constants right after its
  gathers, so one unchanged binary reads 5.4 or 7.7 ns per element by
  environment size alone [DERIVED].
- So moving constants in the binary cannot remedy #120 by itself: a remedy
  must also keep spilled constants away from the loads after a gather, or not
  gather (#22). A timing run on an affected CPU must vary the environment
  size, or it measures one stack position (#97).
- #97, #121: the slow mode at spans of 3 and 7 is set by stack position too
  [DERIVED]; which load is hit is not traced.
- I and M cannot have #120, having no gather instruction. Z is unknown: run
  `tools/audit/gather_probe.cpp` there. K owes `tools/audit/stack_sweep.py`,
  about 5 minutes. Both commands are in `tools/audit/README.md`.
- C runs the same binaries in 0.79 to 0.85 of K's time, and neither the
  compiler (AppleClang 21 against 15) nor v1.3.0 against v1.2.1 changes speed.

**v1.2.1: what is not known [OPEN]**
- Which change produces the gain off Windows. All three Unix legs gain a
  little at one value and none separates the changes.
- The masked-load cost is shown only on Zen 4 under Windows, its
  mechanism inferred from on/off experiments. About 1,400 loads of the
  same shape remain in the AVX3_ZEN4 functions; `ErfcinvVec` and
  `Log1pVec` are changed. `tests/bench_cold.cpp` flags nothing on the
  branch, which says only that this link exposes no such constant. The
  static count is done [DERIVED]: about 1,850 masked constant loads per
  AVX-512 target on Z (2026-12-21, #134). Per kernel file, by K's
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
- v1.3.0 "Consumer surface and audit hardening": the section above.
- v1.4.0 "Measurement and placement": #133 bench placement and mandatory
  tier assertion (timing probes T1–T5, Z core-class leg), #97, #127,
  #120 (diagnosis and remedy choice), #96 re-read under fixed layout.
- v1.5.0 "ISA tuning": #121, #111, #22, #134 masked stores (gated on
  T5), #120's remedy, #135 mode-independent `Round` on SSSE3/SSE2, #136
  Min/Max/ConvertTo semantics guard.
- v1.6.0 "von Mises complement": #19 (was v1.4.0).

Superseded cut of 2026-11-26: v1.3.0 "Scalar paths and ISA tuning"
held #110, #111, #22, #97, #120, #121. The branch
`exp/narrow-lane-scalar` (`23398fa`, not for merge) was to stay on origin
until #110 was done [DECIDED, user, 2026-11-27]. #110 is done, so deleting
it is [OPEN], the user's call: it holds the only copy of the harness that ran
`erfcinv` at one and two lanes (bit-identical, and little faster; figures on
#110).
#19 is a new export with its own unfreeze. Gated work does not roll
between versions: #18, #20, #21, #28, #29, #44 and #95 sit off every
milestone with their trigger on the issue.

**Fourth machine, Ivy Bridge [DERIVED 2026-11-11]** (MacBook Pro 9,1,
i7-3820QM, Linux Mint 22.3, glibc 2.39). It dispatches `SSE4`, so it is
not a new tier: it adds the non-FMA Dekker path at its real cost, a
glibc baseline, and `SSE4` as a native top tier. An uncapped,
tier-asserted ctest run is one of the release validation legs; the quiet
bench re-runs only when the dd path or the table kernels change.
PERFORMANCE.md has its column and ACCURACY.md's matrix its row.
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

**v1.3.0:** none.

## Cross-machine handshakes [OPEN]

- Both libraries pin v1.3.0 [DECIDED, user, 2026-12-21], which replaces the
  v1.2.1 pin their PLAN.md files carry (OldCrow/libstats#340,
  OldCrow/libhmm#155). libhmm adopts and spikes (libhmm #106) against the
  same release (standards workplan tasks 2 and 7; fleet coherence rule).
- **Queued for both, to send once v1.3.0 is tagged [OPEN]:**
  - Bump the pin to v1.3.0. No result moves from v1.2.1 with flush-to-zero
    off; with it on, results are now correct. A sweep with no row moved is
    the per-tier proof.
  - Every function has a `double f(double...)` form, so a one-value call no
    longer needs a length-1 span. Same bits; a uniform surface, not a speedup.
    Qualify the call: `erf(x)` is ambiguous after `using namespace corvus`.
  - Compiler floors rise: MSVC's enforced floor is 19.38.
- **Queued for libstats besides [OPEN]:** its SIMD tier cap can now reach
  corvus (libstats S11). Pass the Highway name (`AVX2`, `SSE4`, `SSSE3`,
  `SSE2`; AVX-512 is `AVX3`, `AVX3_DL` or `AVX3_ZEN4`) to
  `corvus::limit_target()` before any thread calls corvus, and check what it
  returns: `false` changes nothing. On macOS x86-64 there is no run-time SSE2
  tier, and on NEON no lower tier. The limit is process-wide, and a direct
  `hwy::SupportedTargets()` call ends it.
- libstats #156 (open): its v2.5.0 throughput gate waited on v1.2.0, now out.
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

**Audit: IEEE edge cases, placement, SIMD and threading [DERIVED
2026-12-21]:** done; no wrong result under the documented contract on 7 x86
tiers or NEON. The reports and the brief were
removed on 2026-12-24 (git has them at `becdec8`); what is still open is in
`docs/bench-evidence/PLACEMENT-PROBES.md`. The fixes are v1.3.0; still
open are the timing probes T1 to T5, M's P and E cores and Z's core classes
(v1.4.0, a quiet sitting).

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
  Bridge rows (the v1.2.0 ledger's §15.3, clang both sides: lgamma table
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
- #97 cause of the process-to-process speed modes (v1.4.0). [DERIVED
  2026-12-23, from the v1.2.0 raw output] Z's 1.50× mode hits only the first
  rows a program times and slows UCRT's `exp` as well, so it is the core at
  process start, not a kernel, constant or buffer. Not separated: clock ramp,
  Z's two core classes (1.4–1.5×) with an unpinned thread, power throttling.
  Test: pin and warm for 2 s (#133); on I that removed the same symptom. M1's
  1.07–1.30× steps are a different effect, cause unknown. Posted on
  the issue 2026-12-24.
- #111 `lbeta` and `LgammaDiffDd` cost on the non-FMA tier (v1.5.0;
  three questions, no design).
- #120 on Kaby Lake and Coffee Lake a load after an AVX2 gather is delayed at
  page offset 0x7c0 to 0x7cf, so a gather kernel's one-value cost depends on
  where the linker puts its 8-byte literals: 10 to 30 ns per call, at
  about 3 of 64 positions (v1.4.0 diagnosis, v1.5.0 remedy; open: Z, which
  PERFORMANCE.md Kaby figures are affected, a remedy). See "For v1.4.0" above.
- #121 short spans after v1.2.1 (v1.5.0): the 2-to-3 element tail after
  a full vector is 2 to 8 ns slower than the masked one on AVX2; the
  full-vector load still waits on the caller's stores (about 30 ns on
  `erfinv`); `bench_span1`'s write loop is a `memcpy` call on AppleClang.
- #127 JCC-erratum placement sensitivity of the span kernels (v1.4.0; T3).
- #133 bench placement control, mandatory tier assertion (v1.4.0; F1, F9).
- #134 masked stores into kernel state, x86 (v1.5.0; F7, gated on T5).
- #135 `cos`/`sin` under directed rounding on SSSE3/SSE2: a
  mode-independent `ops::Round` (v1.5.0; F5(a), optional in #130).
- #136 guard against kernels that depend on ISA-specific `Min`/`Max`/
  `ConvertTo` semantics (v1.5.0).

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
- [OPEN] AGENTS.md is 9.6 KB (167 lines, after the 2026-12-04 reduction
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
prescale. No log_i0 export (log(i0e) + x composes at < 1 ulp for x ≳ 4, 1.7 on [2, 4]);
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
