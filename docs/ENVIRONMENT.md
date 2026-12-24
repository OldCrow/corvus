# corvus — Environment Reference

Loaded on demand via AGENTS.md's reading map. Covers the development
fleet, toolchains, build options, tier capping/validation recipes, the
CMake standard, and CI design. For kernel/generator/oracle rules see
`docs/NUMERICAL-DOCTRINE.md`.

## Development Fleet

| Machine | OS | CPU | SIMD | Compiler | Validation role |
|---|---|---|---|---|---|
| MacBook Pro 2017 (Kaby Lake) | macOS Ventura | i7-7820HQ | AVX2+FMA | Apple Clang | AVX2 native; SSE4/SSSE3/SSE2 via tier capping (no FMA on those) |
| MacBook Pro 2012 (Ivy Bridge) | Linux Mint 22.3, glibc 2.39 | i7-3820QM | AVX, no AVX2, no FMA: dispatches SSE4 | clang 18 (GCC 13.3 builds clean; not a fleet column) | SSE4 as the native top tier, uncapped: the real dispatch decision on an AVX-without-AVX2 CPU, and the non-FMA path at its real cost. glibc baseline. Quiet bench only when the dd path or the table kernels change |
| Mac Mini M1 | macOS 27 Golden Gate | Apple M1 | NEON (native FMA) | Apple Clang 21 | NEON validation |
| Asus TUF A16 | Windows 11 | Ryzen 7 7445 (Zen 4) | AVX-512 | **clang-cl (GCC unsafe at AVX2 and above, MSVC can't dispatch it)** | AVX3* native; every lower x86 tier via capping |

**corvus deviates from the house Windows default, and this is deliberate.**
The other projects in this fleet (libhmm, libstats, ewcalc and the Python
bindings) use MSVC on Windows, matching Apple Clang on macOS and Clang on
Linux. corvus does not, for accuracy work: MSVC cannot dispatch AVX-512 at
all (see below), so an MSVC build cannot validate or benchmark this
project's widest tier — the one the Ryzen box exists to cover. Use
`clang-cl` by preference, since it keeps the MSVC ABI and so stays
link-compatible with the MSVC-built rest of the fleet (relevant if
libstats/libhmm ever adopt corvus); mingw-w64 GCC is the second option and
is not ABI-compatible with MSVC. MSVC remains fully supported *as a
consumer toolchain* — it compiles clean, passes every gate, and is the
first of the CI Windows job's two builds because it is the strictest
diagnostic gate and the likeliest consumer default. The exception is about which compiler
produces *validation numbers*, not about which compilers must work.

At session start, verify which machine you are on (`uname -m`,
`sysctl -n machdep.cpu.brand_string`) before interpreting SIMD dispatch,
accuracy, or benchmark results — the active tier and FMA availability
change per machine.

**On the Ryzen box, the compiler decides whether AVX-512 exists at all.**
Highway puts every AVX3\* target in `HWY_BROKEN_TARGETS` under MSVC, so an
MSVC build silently tops out at AVX2 while still looking like a clean pass
— never make an AVX-512 claim from one. Use Clang (clang-cl), which
dispatches `AVX3_ZEN4` natively. mingw-w64 GCC also dispatches it but is
**disqualified for every tier above 128-bit**. Cause: GCC 16.1 accesses
the ms_abi temporaries for 256- and 512-bit by-value vector arguments and
returns (what HWY_NOINLINE outlining creates) with aligned `vmovapd`, but
allocates them with only the ABI's 16-byte stack alignment, so whether a
binary faults is call-chain luck. No `-O` level or flag rescues it. The
failure is a trap, never silent corruption, so GCC runs that completed
produced valid numbers. Minimal repros are attached to GCC PR
126741. GCC remains fine for the 128-bit tiers
(SSE2/SSSE3/SSE4). `tools/sweep_tiers.ps1` therefore defaults to
clang-cl, and the uncapped native build must be clang-cl too. Run both
from a vcvars64 environment, so link.exe and the SDK's rc.exe resolve.

**Both Windows hazards are enforced at configure time**
(`cmake/ToolchainGuard.cmake`, #36), not only described here:
- mingw GCC (also Cygwin/MSYS GCC — same ABI, untested) with any AVX2-or-
  wider target compiled in is a `FATAL_ERROR` naming GCC PR 126741. The
  guard does not parse `CORVUS_DISABLED_TARGETS`; it compiles a probe
  against Highway's own `HWY_TARGETS`, so a partial cap cannot pass as a
  full one — `"HWY_AVX3|HWY_AVX2"` still compiles `AVX3_DL`/`AVX3_ZEN4`/
  `AVX3_SPR` and is refused. The qualified 128-bit cap is
  `-DCORVUS_DISABLED_TARGETS="(HWY_AVX2|(HWY_AVX2-1))"` (AVX2 and everything
  more advanced, including targets a future Highway adds).
  `-DCORVUS_ALLOW_UNSUPPORTED_TOOLCHAIN=ON` downgrades the error to a
  warning; nothing else sets it. There is no GCC version condition because
  no fixed release exists — #29 is the trigger to add one.
- Real MSVC is capped at AVX2 by corvus itself (`(HWY_AVX3|(HWY_AVX3-1))`
  OR-ed into `HWY_DISABLED_TARGETS`), so a change to Highway's blocklist
  cannot silently widen an MSVC build nobody validated. The cap is announced
  on every MSVC configure — `WARNING` top-level (Visual Studio surfaces it),
  `NOTICE` when corvus is a subproject — regardless of the configuring
  machine's CPU, since the cap governs what is compiled, not what the host
  can run. `CORVUS_MSVC_UNBLOCK_AVX512=ON` lifts both caps.
- clang-cl and GNU-driver clang pass untouched: the guard keys on the
  compiler ID (`GNU`/`MSVC`), never on CMake's `MSVC`/`MINGW` variables.
Confirm the active set before trusting any tier result:
`build/_deps/highway-build/hwy_list_targets`. Also note `AVX3_SPR`
(Intel Sapphire Rapids) and `AVX10_2` are not available on Zen 4, so
"AVX3\* native" means `AVX3`, `AVX3_DL`, and `AVX3_ZEN4` only.

The MSVC blocklist is one unconditional entry in `hwy/detect_targets.h`
(`HWY_BROKEN_MSVC`), citing a 2016 codegen bug with no compiler-version
floor — unlike every sibling entry in that file, which all gate on a
version. `-DCORVUS_MSVC_UNBLOCK_AVX512=ON` overrides it via Highway's own
sanctioned `#ifndef` escape hatch. It is OFF by default and should stay
that way for anything whose numbers get published: upstream declares the
path untested, so results from it are ours to defend, not Highway's. The
override is scoped `PRIVATE` to the `corvus` target and needs no Highway
rebuild — `ChosenTarget::GetIndex` masks with the *calling* TU's
`HWY_CHOSEN_TARGET_MASK_TARGETS` by design, so corvus may legitimately
compile a wider target set than the linked `libhwy`. Note that CMake's
`MSVC` variable is also true for clang-cl, which Highway does *not*
blocklist (`HWY_COMPILER_CLANGCL` is a separate macro); the option
therefore checks `CMAKE_CXX_COMPILER_ID` and warns if it is a no-op.

When running mingw-built test binaries, invoke them from PowerShell or put
the WinLibs `mingw64/bin` first on `PATH` — a Git Bash shell puts Git for
Windows' own `libstdc++-6.dll` ahead of it, and the ABI mismatch segfaults
the test before it prints anything.

**MSVC version floor: cl 19.38+ (VS 2022 17.8) enforced fatally at
configure, 19.44 (17.14) supported** — the fleet's two floors
(`cmake/CompilerFloor.cmake`, README "Platforms and compilers"). Until
2026-12 corvus enforced 19.30 for the reason below; the fleet floor is
higher and covers it. The "MSVC's default does not contract" premise that lets corvus
set no FP flag for real MSVC holds only from 17.0; before that,
`/fp:precise` contracted `a*b+c` to FMA whenever `/arch:AVX2` or higher
was on the command line, and MSVC has no contract-off switch — a VS 2019
user adding `/arch:AVX2` (natural for a SIMD library) would silently fuse
the dd layer's TwoSum/Fast2Sum. Rejecting user `/arch:` flags at
configure was considered and declined: on the enforced floor
`/fp:precise` does not contract regardless of `/arch:`, so the flag is
harmless there and policing it adds nothing. It does change what is
compiled, though: since #131 (audit F6) configure names any `/arch:`,
`-march`, `-mcpu` or `-m<isa>` flag corvus's targets inherit, because
the flag raises every Highway target's baseline (below it nothing is
built; SSE4 and SSSE3 come out VEX-encoded). The check is
`corvus_isa_flags` in `cmake/ToolchainGuard.cmake`. The IntelLLVM branch of the
contraction regex is unvalidated, because no icpx machine is in the
fleet. Since #78 it gets `-fno-fast-math` against icpx's default
`-fp-model=fast`, and `src/fp_guard.h` refuses the build if that override
does not take.

**Which Highway headers get compiled (#140, #62).** CMake passes Highway's
directory as `-isystem`, and compilers search `CPATH` and `-I` directories
before any `-isystem`, so another Highway there replaces the one CMake
chose. On macOS that is the default: `/usr/bin/c++` is an `xcrun` shim that
sets `CPATH=/usr/local/include` when no sysroot is given, the prefix of
Homebrew on Intel and of a plain source install. Any other prefix (MacPorts,
Fink, `/opt/homebrew`, an environment module) does the same once it is on
`CPATH` or `-I`. `cmake/FindOrFetchHighway.cmake` has two defences:
- Clang with the GNU driver gets the chosen directory as `-I`, which comes
  before `CPATH`, and `--system-header-prefix=hwy/`, so the headers stay
  system headers under `-Wpedantic -Werror` (#62; not a `-Wno-` suppression,
  which would hide the same warning in corvus code).
- Every compiler gets `CORVUS_HWY_EXPECTED`, the version in the chosen
  `hwy/base.h`; `src/ops-inl.h` stops the build if the compiler opened
  another. It compares versions, so it cannot tell two trees that both say
  1.4.0 apart.

If the build stops there, take the other Highway off `CPATH` or
`CMAKE_CXX_FLAGS`, or build with the one it finds. ctest covers both:
`hwy_headers_tripwire` (every compiler) and `hwy_headers_order` (Clang with
Ninja or Makefiles, where the chosen directory is not one the compiler
searches by itself; so not on an Intel Mac with Homebrew's Highway).

**macOS: Homebrew GCC must be capped below AVX10.2.** Uncapped, GCC 16
emits AVX10.2 mnemonics (`vcvttpd2qqs`) that Apple's assembler rejects, so
the build fails at assembly. `-DCORVUS_DISABLED_TARGETS=HWY_AVX10_2` is
enough: on Kaby Lake (GCC 16.1, 2026-10-16) that cap alone builds with
`CORVUS_DEV_WARNINGS=ON CORVUS_WERROR=ON` at 0 warnings and passes the full suite
under `CORVUS_EXPECT_TARGET=AVX2`; the wider AVX2 cap used for the #43
`-Werror` leg works too. GCC on macOS is a diagnostics leg only; no
validation number comes from it (Apple Clang is the macOS compiler in the
fleet table).

## Build detail

```sh
cmake --preset release -G Ninja      # Ninja preferred; only windows-clang-cl pins one
cmake --build build
ctest --test-dir build --output-on-failure
```
Manual alternative (no preset): `cmake -B build -DCMAKE_BUILD_TYPE=Release -G Ninja`.
- Generator: Ninja preferred (faster, identical behavior across macOS/
  Linux/Windows-with-vcvars); Unix Makefiles works, nothing depends on it.
  Only the `windows-clang-cl` preset pins a generator (Ninja, because
  clang-cl needs it); for every other preset pass `-G Ninja` alongside
  `--preset` (CI does the same, except the Windows CI job — see the CI
  section: it deliberately uses the default VS generator, no vcvars).
- Windows vcvars bootstrap (required for Ninja with cl or clang-cl —
  neither compiler nor link.exe resolves outside a VS dev shell; this
  is the non-interactive recipe):
  ```powershell
  $vs = & "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe" -latest -property installationPath
  cmd /c "call `"$vs\VC\Auxiliary\Build\vcvars64.bat`" && cmake -B build-msvc-ninja -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=cl -DCMAKE_CXX_COMPILER=cl && cmake --build build-msvc-ninja"
  ```
  Same wrapper for clang-cl (swap the compiler names). Per-TU compile
  timing: Ninja only — touch exactly one source file, rebuild, read
  that edge's `(end_ms − start_ms)` from `.ninja_log`; verify exactly
  one dirty edge first with `ninja -n`. MSBuild batches/parallelizes
  ClCompile and cannot give clean per-TU numbers.
- Build types (single-config default Release — house rule: perf and
  accuracy numbers from optimized builds only):
  - `Release` — benchmarks, accuracy validation, distribution
  - `RelWithDebInfo` — profiling (symbols for Instruments/perf)
  - `Debug` — debugger sessions; pair with `-DCORVUS_SANITIZE=address;undefined`
- Options (all `CORVUS_`-prefixed): `CORVUS_BUILD_TESTS` and
  `CORVUS_BUILD_EXAMPLES` (top-level only by default), `CORVUS_DEV_WARNINGS` (-Wall -Wextra -Wpedantic; top-level
  only, never exported), `CORVUS_WERROR` (CI), `CORVUS_DISABLED_TARGETS`
  (tier capping), `CORVUS_SANITIZE`, `CORVUS_MSVC_UNBLOCK_AVX512` (OFF;
  see the MSVC/AVX-512 caveat above — configuring with it ON emits a
  deliberate `message(WARNING)`), `CORVUS_ALLOW_UNSUPPORTED_TOOLCHAIN`
  (OFF; the toolchain guard's escape hatch, above).
- FP flags (`CORVUS_FP_FLAGS`): `-fno-fast-math -ffp-contract=off` for
  GCC/Clang/AppleClang/mingw/IntelLLVM, the same through `/clang:` for
  clang-cl, `/fp:precise` for real MSVC (whose contraction default is
  covered by the version floor above, enforced fatally at configure).
  `-fno-fast-math` (#78) resets a parent project's `-ffast-math` or
  `/fp:fast`, and each component flag given alone, and comes before
  `-ffp-contract=off` because it also resets Clang's contraction.
  `src/fp_guard.h` is the tripwire: `#error` on `__FAST_MATH__`,
  `__FINITE_MATH_ONLY__` = 1, GCC's `__ASSOCIATIVE_MATH__` /
  `__RECIPROCAL_MATH__` / `__NO_SIGNED_ZEROS__`, and `_M_FP_FAST`. Clang
  defines no macro for `-fassociative-math` or `-freciprocal-math` given
  alone, so for those the override is the only defence. ctest checks
  both halves: `fp_guard_override` (fast flag, then `CORVUS_FP_FLAGS`;
  the guard stays silent, and NaN and signed zero stay IEEE) and
  `fp_guard_tripwire` (fast flag alone; the build must stop on the
  guard's text). The public-API tests take `CORVUS_FP_FLAGS` too (#78
  I-5). For icpx (`IntelLLVM`), the override is unvalidated.
- Checking that contraction is off: an A/B build (`-ffp-contract=off`
  against `fast`) has no signal on AppleClang/NEON. The kernels issue
  `Mul` and `Add` as separate Highway calls, so Clang never sees an
  `a*b+c` to fuse, and both builds give the same object (NEON-AUDIT.md F2).
  The check there, and the stronger one anywhere Clang is used, is a
  count: the LLVM IR holds no `llvm.fmuladd` and no `contract` flag, and
  each TU's vector FMA instructions (FMLA/FMLS on arm64) equal its
  explicit `llvm.fma` calls, with no scalar FMADD family
  (NEON-AUDIT.md §3.2 has the commands). Done for AppleClang/NEON (M). On
  clang-cl, Z confirmed only that all 19 TUs carry the flag
  (compile_commands.json); the count is not run there, nor for GCC or
  MSVC.
- Highway: uses system install (1.4+) if `find_package(hwy)` succeeds, else
  FetchContent of a pinned version (network on first configure). The pin
  tracks the version the accuracy audit ran against — bump only with a
  revalidation pass. `CORVUS_HWY_PIN` in `cmake/FindOrFetchHighway.cmake`
  holds it; a system Highway at any other version configures with a
  warning (#131, audit F10). `-DCMAKE_DISABLE_FIND_PACKAGE_hwy=ON` skips
  the system install and fetches the pin.

## CMake standard

Full rules: [CMake House Style](https://github.com/OldCrow/standards/blob/main/CMAKE-HOUSE-STYLE.md)
in the fleet standards repo — corvus is its reference implementation, so this
section restates rather than deviates. It is self-sufficient for this repo.

- Target-first: no directory-scope `include_directories`/`link_libraries`/
  global flags; interface vs build separation via generator expressions
  (`$<BUILD_INTERFACE:>`/`$<INSTALL_INTERFACE:>`).
- Requirements that consumers inherit are PUBLIC on the target and must
  survive export: C++20 travels as `target_compile_features(corvus PUBLIC
  cxx_std_20)` (the header uses std::span), never as directory variables.
- Warnings are PRIVATE and top-level-gated — a consumer building corvus
  via FetchContent must never inherit our -Werror.
- The static lib builds with POSITION_INDEPENDENT_CODE for future pybind11
  bindings (pycorvus, per the pylibhmm/pylibstats pattern).
- `compile_commands.json` exported when top-level (clangd; note clangd
  still can't model foreach_target self-inclusion — spurious N_SSE4/N_AVX3
  diagnostics in kernel TUs are expected and harmless).
- Minimum CMake 3.25 (PROJECT_IS_TOP_LEVEL, FetchContent SYSTEM keyword).
- Tier capping for native per-tier validation:
  `cmake -B build-avx2 -DCORVUS_DISABLED_TARGETS="HWY_AVX10_2|HWY_AVX3_SPR|HWY_AVX3_ZEN4|HWY_AVX3_DL|HWY_AVX3"`
  (pipe-separated HWY_* macros; same idea as libstats' LIBSTATS_MAX_SIMD_TIER).
  Cap the *whole* AVX-512 family including `HWY_AVX10_2` — leaving it out
  works only for as long as `HWY_BROKEN_AVX10_2`'s compiler-version gate
  holds, and that one expires.
- **Assert the tier, never assume it.** `CORVUS_EXPECT_TARGET=<name>` in the
  environment makes every test and bench fail (exit 2, before doing any work)
  if runtime dispatch did not land on that target; unset means report-only.
  Use it with every cap — a cap that fails to bite otherwise leaves a green
  suite measuring a tier nobody asked for, which is exactly what
  `HWY_BROKEN_MSVC` does silently. CI sets it on every sweep iteration.
- **Never call `hwy::SupportedTargets()` after `limit_target()`** (#128) in
  a test, tool or benchmark. In Highway 1.4.0 a bare call puts dispatch back
  on the CPU's best target, silently, and every later corvus call runs there;
  `HWY_SUPPORTED_TARGETS` and `hwy::SupportedAndGeneratedTargets()` make the
  same call. Ordinary `HWY_DYNAMIC_DISPATCH` is safe. Read the targets before
  setting the limit, and check `active_target()` again after the work, not
  only before it: `edge_probe` once ran AVX2 under the names SSE4 and SSSE3
  because it checked only before. Library users cannot reach this through
  corvus, which exposes no Highway call; USER-GUIDE §9 covers programs that
  use Highway themselves. Recheck when the Highway pin moves.
- Naming: Highway's "AVX3" (HWY_AVX3 and its _DL/_ZEN4/_SPR variants) means
  AVX-512 — Highway-internal terminology, not an Intel ISA name. Expect it
  in build output, ActiveTarget() strings, and CORVUS_DISABLED_TARGETS.
- `install` target only exists when Highway came from find_package (see
  the CMakeLists comment).
- Presets (`CMakePresets.json`, schema 6, min CMake 3.25 — matches this
  repo's existing minimum): `release` → `build/`, `debug` → `build-debug/`,
  `rel-with-debug` → `build-relwithdebinfo/`, plus the `sanitize` extra →
  `build-san/` (Debug + `CORVUS_SANITIZE=address;undefined`, own binaryDir
  so it never leaves a sticky cache variable in `build/`), and
  `windows-clang-cl` → `build-clangcl/` (Release, clang-cl, the only preset
  that pins a generator — Ninja). Every other preset leaves the generator
  unset; pass `-G Ninja` alongside `--preset`.

## Per-tier validation recipe

Run on each machine; caps only remove tiers. On Windows use
`tools/sweep_tiers.ps1`, which does the same thing, runs the gates
individually, and aborts on the first configure/build/gate failure
(benchmarks are a separate script, `tools/quiet_bench.ps1` on Windows /
`tools/quiet_bench.sh` on macOS+Linux — quiet-machine
bench passes for docs/PERFORMANCE.md, self-gated on ambient load) — a
build failure otherwise leaves the *previous* tier's binaries in place
and the next iteration re-measures them under the new tier's name:
```sh
BASE="HWY_AVX10_2|HWY_AVX3_SPR|HWY_AVX3_ZEN4|HWY_AVX3_DL|HWY_AVX3"
for TIER in AVX2 SSE4 SSSE3 SSE2; do
  case $TIER in
    AVX2)  CAP="$BASE" ;;
    SSE4)  CAP="$BASE|HWY_AVX2" ;;
    SSSE3) CAP="$BASE|HWY_AVX2|HWY_SSE4" ;;
    SSE2)  CAP="$BASE|HWY_AVX2|HWY_SSE4|HWY_SSSE3" ;;
  esac
  cmake -B build-cap -DCORVUS_DISABLED_TARGETS="$CAP" && \
  cmake --build build-cap && \
  CORVUS_EXPECT_TARGET="$TIER" ctest --test-dir build-cap --output-on-failure
done
```

`sweep_tiers.ps1` MUST run under `pwsh` (PowerShell 7+), never Windows
PowerShell 5.1: 5.1 silently fails to apply the pipe-delimited
`CORVUS_DISABLED_TARGETS` caps, so every "capped" iteration builds the
full target set and runs under the native tier's name (e.g. AVX3_ZEN4
silently running under the AVX2 label) — the script's own
`CORVUS_EXPECT_TARGET` assertion is the tripwire that catches it. The
script also documents its own single-element-splat gotcha at the top;
read it before editing the `$gates` array handling.

**Route census** (#82 T7; rule in NUMERICAL-DOCTRINE.md, test doctrine). A
separate build with `-DCORVUS_ROUTE_CENSUS=ON` turns on the route markers;
its `hunt_probe` prints the routes each row takes. On Windows, configure it
from a vcvars64 shell like build-clangcl:
```sh
cmake --preset windows-clang-cl -B build-census -DCORVUS_ROUTE_CENSUS=ON
cmake --build build-census --target hunt_probe
python tools/hunt/route_census.py --build build-census
```
The census build's gates pass like any other, but never ship it or take
numbers from it.

Benchmarks (`bench_*`, not ctest-registered): Release build, quiet machine
only; numbers taken on a loaded machine are indicative and must be labeled
as such wherever they are recorded.

## CI

Fleet-wide workflow rules: [CI House Style](https://github.com/OldCrow/standards/blob/main/CI-HOUSE-STYLE.md)
— several of them were derived from this repo's workflow.

`.github/workflows/ci.yml`. Runner minutes are a budgeted resource even on
a public repo (lesson from libstats' temporary private phase) — keep the
surface lean and justify every runner:
- Linux x86-64 (cheap): sequential tier sweep AVX2->SSE2 in ONE job
  (Highway builds once; a matrix would multiply setup and Highway builds),
  plus ASan+UBSan Debug build in the same job. Its last step builds and
  tests a `git archive` of the tree, the release tarball, on one capped
  tier: the only check that a shipped file has not come to depend on
  something `.gitattributes` keeps out of releases.
- macOS arm64 (expensive class): the only runner producing new information
  (native NEON silicon; counts as real-silicon validation). Two builds in
  one job, because hosted Apple silicon is not guaranteed: the same image
  ran on an M1 and on a BF16-capable core that dispatched NEON_BF16
  (2026-10-20). A native build keeps NEON_BF16 compiling under `-Werror`
  and runs the gates unasserted; a build capped with
  `CORVUS_DISABLED_TARGETS="(HWY_NEON-1)"` and asserted with
  `CORVUS_EXPECT_TARGET=NEON` feeds the ULP report and ACCURACY.md's NEON
  row.
- Windows x86-64 / MSVC: **toolchain coverage, explicitly not tier
  coverage.** It
  is the only job that sees MSVC-only diagnostics (`/W4 /WX`) and the only
  one using a multi-config generator — a `set_property(CACHE
  CMAKE_BUILD_TYPE)` bug broke the VS generator while Ninja stayed green,
  invisible to both other jobs. No `-G` is passed on purpose: CMake's
  Windows default is the newest installed Visual Studio, so the job follows
  runner images without pinning a version, needs no vcvars shell, and needs
  no third-party setup action. `CORVUS_EXPECT_TARGET=AVX2` is stable there
  without capping because `HWY_BROKEN_MSVC` pins the ceiling. Never add
  `CORVUS_MSVC_UNBLOCK_AVX512=ON` to it — that manufactures a green
  "Windows passing" that reads as AVX-512 validation on an untested code
  path and unguaranteed runner silicon.
- Windows x86-64 / clang-cl: a second build in the SAME job (no new
  runner; reuses the MSVC configure's Highway checkout). clang-cl is the
  toolchain corvus recommends on Windows and the only source of its
  Windows validation numbers; since #43 it also builds a different kernel shape from MSVC
  (`CORVUS_OUTLINE` inlines hot regions everywhere but MSVC). Runs the
  `windows-clang-cl` preset inside vcvars64, located with the image's own
  `vswhere` (no third-party action). The compiler is Visual Studio's
  bundled clang-cl (`VC\Tools\Llvm\x64\bin`), not the image's standalone
  LLVM: each MSVC standard library requires a minimum Clang, and the
  standalone one fell behind it (#112). Capped at AVX2 with
  `CORVUS_DISABLED_TARGETS` and asserted with `CORVUS_EXPECT_TARGET=AVX2`:
  unlike MSVC, clang-cl dispatches AVX-512 when the runner has it, and
  hosted silicon is not guaranteed. AVX-512 stays a Zen 4 manual stop.
- Supported floors (`cmake/CompilerFloor.cmake`): two jobs, AppleClang 16
  (Xcode 16.0) on macos-15 and MSVC 19.44 on windows-2022. Each pins its
  image, asserts the compiler it got, and fails on a floor warning.
- Docs-only changes skip CI; concurrency cancellation; per-job timeouts.
- Deliberately absent: required status checks (incompatible with
  direct-push-to-main workflow). Caching is limited to the pinned Highway
  prefix (ci.yml), added when its source build grew the minutes; nothing
  else is cached. AVX-512 cannot run on hosted runners — Ryzen stays a
  manual validation stop.
- `lint-workflows.yml` carries the fleet actionlint + zizmor pair, and
  every action in both workflows is SHA-pinned with a `# vX.Y.Z` comment
  plus `persist-credentials: false` on every checkout.
- Workflow security: GITHUB_TOKEN read-only (repo setting + workflow
  `permissions:`), no event-payload interpolation in `run:` blocks,
  Dependabot keeps action versions fresh across all SHA-pinned actions.
