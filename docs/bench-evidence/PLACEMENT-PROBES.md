# Placement: what was measured, and the timing probes still to run

The open part of the December 2026 audit of IEEE edge cases, placement, SIMD and
threading, kept for #133 and #134 (v1.4.0). The audit found no wrong result under
the documented contract. Its other findings are fixed or tracked in #133 to #136,
and its probes are in `tools/audit/`.

The three sections below are unedited. "PERFORMANCE.md §N" means section N of
`PERFORMANCE-LEDGER-v1.2.0.md`. `S` is the auditor's scratch folder on the Zen 4
machine, which was not kept. "The brief", "§3.x" and other section numbers refer
to the reports, which git history has at `becdec8`:
`docs/PLACEMENT-SIMD-THREADING-AUDIT.md`, `docs/NEON-AUDIT.md` and
`docs/AUDIT-BRIEF-PLACEMENT-SIMD-THREADING.md`.

### F1. The bench harness does not control where buffers, code or the thread sit — Medium

- **Where.** `tests/bench_erf.cpp:51`, `tests/bench_digamma.cpp:113` and the
  other benches (133 `std::vector<double>` sites in `tests/bench_*.cpp`);
  `tools/quiet_bench.ps1:197`, `tools/quiet_bench.sh:79` (the bench runs
  with no affinity, priority or core-class control); `CMakeLists.txt` (no
  alignment option; the artefact is a static library).
- **Mechanism.** (a) Input and output come from `std::vector`, so their
  alignment and their distance modulo 4096 are the allocator's choice.
  (b) The library is static: each executable's link decides where every
  kernel and every constant lands. (c) Nothing pins the bench thread.
- **Evidence, CONFIRMED (addresses only, no timing).**
  - `S\delta_probe.exe`, 8 fresh processes on Z, bench-shaped allocations:

    | n | in mod 64 | (out − in) mod 4096 |
    |---|---|---|
    | 1,000 and 4,001 | 0 | 3392 |
    | 10,000 | 0 | 2240 in 7 processes, 2208 in 1 |
    | 100,000 and 1,000,000 | 32 | 0 |

    So on Z the two largest sizes of `bench_erf` and `bench_erfc` run every
    64-byte load and store across a cache-line boundary and the smaller
    sizes run none; the size column mixes cache size with alignment. The
    distance is not constant between processes.
  - Orchestrator re-run, 5 processes started from a different parent shell:
    n = 1,000 gave distance 3968 (not 3392) every time, and `in mod 64` at
    n ≤ 10,000 alternated between 0 and 32 from one process to the next;
    n ≥ 100,000 matched the table. Placement depends on the launching
    environment as well as the allocator, so the table above is one
    environment's sample, not Z's constant.
  - `S\lay1.map` against `S\lay2.map`: the same `corvus.lib` linked into two
    programs puts `ErfImpl@N_AVX3_ZEN4` at `…1960` (32 mod 64) in one and
    `…7280` (0 mod 64) in the other, and `kErfTable` at page offset `0x3c0`
    against `0x240`.
  - No `affinity`, `taskset`, `priority` or `taskpolicy` in either script
    (grep).
- **Effect, INFERRED.** Line-split vector access, 4 KiB aliasing between
  the store stream and the load stream, loop alignment (and on Kaby Lake the
  jump-on-32-byte-boundary microcode penalty) and SMT-sibling load can each
  move a kernel by as much as the differences PERFORMANCE.md reports in
  places. Z's observed distances (3392, 2240, 0) are outside the window
  where the next load overlaps the last store, so 4 KiB aliasing is unlikely
  in Z's recorded runs; macOS and glibc allocators were not sampled.
- **Tiers and OSes.** All. Core-class mixing applies to M (4 P and 4 E
  cores) and to Z: the libstats audit measured two of Z's six cores
  (Windows scheduling class 1, cores 0 and 4) 1.4–1.5× faster than the
  other four, and an unpinned timing thread moving between them
  (orchestrator correction; the auditor first recorded Z as homogeneous).
  K and I have one core class.
- **Should a span entry defend itself against 4 KiB aliasing?** No. It
  would need a copy or a peel on every call, and corvus allows exact
  aliasing by contract. Document it for callers once T1 has measured it.
- **Change.** Bench. Allocate page-aligned, place `in` and `out` at chosen
  offsets, print both offsets and the kernel's address modulo 64 beside
  every figure, pin the thread where the OS allows, and add an offset sweep
  (§5 T1).
- **Invalidates.** Nothing proven. Candidates: PERFORMANCE.md §5 (its own
  text names buffer placement as the suspect), the n ≥ 100,000 rows of §3 on
  Z, §12.1 and §13.1 (Kaby Lake A/B from two build trees: two layouts),
  §8.2 and §11 M1 rows.
- **Probe.**
  ```cpp
  // S\delta_probe.cpp — run in several fresh processes
  for (size_t n : {1000u, 4001u, 10000u, 100000u, 1000000u}) {
    std::vector<double> in(n), out(n);
    std::printf("n=%zu:in%%64=%u,delta=%u  ", n, (unsigned)((uintptr_t)in.data() & 63),
                (unsigned)(((uintptr_t)out.data() - (uintptr_t)in.data()) & 4095));
  }
  ```
  Layout: `clang-cl /O2 /MD /EHsc /std:c++20 /I include lay1.cpp
  build-audit-clangcl\corvus.lib build-audit-clangcl\_deps\highway-build\hwy.lib
  /link /MAP:lay1.map`, then search the map for `ErfImpl@N_AVX3_ZEN4`
  (`lay1.cpp` calls `erf`; `lay2.cpp` calls `erf`, `lgamma`, `beta_p_inv`).

## 5. Timing probes, in run order per machine

None was run. Each needs a quiet sitting, Release, a program that links only
the library, and `CORVUS_EXPECT_TARGET` set.

**T1 (Z first, then K, I, M): buffer placement.** `S\t1_offsets.cpp`
(compiles clean at `/W4`; not run). Usage `t1_offsets erf 4001`, then
`digamma01`, `i0` (the PERFORMANCE.md §5 bands) and `exp`.

```cpp
// For each input alignment and each in->out distance, time the same seeded
// data: median of 51 after a warm-up, as tests/bench_*.cpp do.
static double Time(Fn f, const double* in, double* out, size_t n) {
  f({in, n}, {out, n});
  double t[51];
  for (double& x : t) {
    const auto t0 = std::chrono::steady_clock::now();
    f({in, n}, {out, n});
    g_sink = out[n / 2];
    x = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / (double)n;
  }
  std::nth_element(t, t + 25, t + 51);
  return t[25];
}
// a, b: page-aligned blocks of n*8 + 3*4096 bytes; data: seeded inputs
const int in_off[] = {0, 8, 16, 32, 56};                                            // in mod 64
const int delta[] = {0, 8, 16, 24, 32, 64, 128, 256, 1024, 2048, 3392, 4032, 4088}; // (out-in) mod 4096
for (int io : in_off) {
  double* in = reinterpret_cast<double*>(a + io);
  std::memcpy(in, data.data(), n * 8);
  for (int d : delta)
    std::printf(" %7.2f", Time(f, in, reinterpret_cast<double*>(b + ((io + d) & 4095)), n));
  std::printf("\n");
}
```

Read: the first cell is printed three times for the run-to-run spread; a
row or column outside that spread is a placement effect. If the 1.50× slow
mode of §5 appears at fixed offsets, #97 has its cause and the benches need
F1's change. If the table is flat, placement of the caller's buffers is
cleared for that kernel.

**T2 (Z, K, I): thread placement.** The same bench unpinned, pinned to one
logical CPU with its SMT sibling idle, and pinned with a busy loop on the
sibling; a difference beyond the spread means recorded figures depend on
scheduling.

```bat
bench_erf.exe
cmd /c start /wait /b /affinity 0x4 bench_erf.exe
rem repeat with a busy loop started under /affinity 0x8 (the sibling of 0x4 on Z)
```
```sh
taskset -c 2 ./tests/bench_erf   # I; sibling: /sys/devices/system/cpu/cpu2/topology/thread_siblings_list
```
macOS offers no hard pinning, so on K record the unpinned spread only.

On Z, add a core-class leg: pin once to a fast-class core and once to a
slow-class core, both with the SMT sibling idle. Read each logical CPU's
class first (`GetSystemCpuSetInformation`, field `EfficiencyClass`; libstats
`tools/bench/sustained_timing.h`, `placementCpus`, does this) rather than
assuming the mask: the libstats audit found cores 0 and 4 in the fast
class. A ratio near 1.4 between the legs means every unpinned Z figure in
PERFORMANCE.md may mix the two classes.

**T3 (K first, then Z): code layout.** Two builds of one source tree that
differ only in layout:
`-DCMAKE_CXX_FLAGS=-mbranches-within-32B-boundaries` against none on K
(the Kaby Lake jump penalty), and on both machines one extra unused
function of 16, 32 and 48 bytes linked ahead of the library to shift every
kernel modulo 64. Run `bench_erf`, `bench_erfinv`, `bench_digamma`. If two
layouts of identical source differ by as much as an A/B row in §12.1 or
§13.1, those rows need both builds repeated with layouts matched, as #120
already did for constants.

**T4 (M): core class.**

```sh
./tests/bench_erf                 # default QoS
taskpolicy -b ./tests/bench_erf   # background QoS: efficiency cores only
```
and in the bench, record the core around each timed repetition and drop
those on an efficiency core:
```cpp
size_t cpu; pthread_cpu_number_np(&cpu);   // M1: 0-3 efficiency, 4-7 performance
```
The ratio of the two runs bounds what one migrated repetition does to a
median; the per-repetition record says how often it happened in the M1
passes behind §8.2 and §11.

**T5 (Z at AVX2 by run-time cap, K): masked stores (F7).** `bench_betainv`
and `bench_gammainv` on a tree where `BetaInvConsider` and `BetaInvSeedS2`
blend with `IfThenElse` in registers and store whole vectors, against the
shipped tree, two build trees. A machine with a Zen 2 or Zen 3 core would
show the microcoded `vmaskmovpd` case; the fleet has none.

## 6. Not checked

| what | why | what it needs |
|---|---|---|
| NEON against the mpmath oracle; Z's 87,927-row edge file on NEON; the §3.4 guard on NEON | M ran its own pool (§3.5, §3.6), not Z's rows or the oracle | on M: `edge_probe` with `--tiers=native` on `S\edges.txt`, diff against `S\res\`; §3.4 |
| `N_NEON_BF16` slice | compiled; M1 has no BF16 | an M2 or later |
| AVX2 and SSE4 as native top tiers | K and I unreachable; Z ran them capped and by run-time selection | the same on K and I |
| AVX3_SPR, AVX10_2 | compiled, but no fleet machine can run them | a Sapphire Rapids class machine, or Intel SDE (an emulator, so correctness only). Done under SDE 2026-12-23, both pass: `docs/bench-evidence/2026-12-23-sde-v1.3.0/` |
| GCC and MSVC builds (AppleClang: M, §3.6) | the brief limits Windows builds to clang-cl; other hosts unreachable | `compile_commands.json` from each preset; the edge probe on each |
| contraction A/B across compilers | same | library built with and without `-ffp-contract=off` per compiler, edge rows diffed |
| `beta_q_inv` against the oracle; 90 `beta_p_inv` rows | mpmath time and memory limits at extreme shapes | `python S\score_oracle.py <repo> S --fns=beta_q_inv --budget=3000`, repeated until `todo 0` |
| gather index range by instrumentation | not done; the page probe and the path sweep found no bad gather, but a gather that reads inside the image would not fault | record min and max index per `ops::GatherIndex` call site over the edge rows in a scratch build |
| subnormal inputs under DAZ; flags per edge row | only a benign sample was swept | extend `S\fpenv_probe.cpp` to the edge file |
| ThreadSanitizer on x86; first-call race on x86 tiers other than AVX3_ZEN4 (NEON done under TSan by M, §3.6) | not available under clang-cl here; the probe ran native only | Linux or macOS: `-fsanitize=thread` with `S\conc_probe.cpp` |
| allocator placement on macOS and Linux | K, I, M unreachable | `S\delta_probe.cpp` in 8 fresh processes on each |
| all timing | reserved by the brief | §5 |
| hunt reports' tier attribution | the hunt's build directories are not in this worktree | F4's fix, then one hunt |
