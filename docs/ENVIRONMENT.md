# corvus — Environment Reference

These are the maintainer notes for building, validating and testing corvus: the
machines it is developed on, toolchain traps, build options, the per-tier
validation recipe and the design of CI. To build corvus as a user, start with the
README instead.

The notes are written for people. Each section also stands alone, so that a
coding agent working under a maintainer's direction can load the part it needs
through the reading map in [AGENTS.md](../AGENTS.md).

| For | Read |
|---|---|
| Knowing what a machine can validate | Development fleet |
| Building on Windows, or choosing a compiler there | Windows toolchains |
| A build that picks up the wrong Highway; Homebrew GCC | macOS toolchains |
| Presets, options, floating-point flags | Build detail |
| Editing CMake files | CMake standard |
| Checking every tier; benchmarks | Per-tier validation recipe |
| Editing the workflows | CI |
| Kernel, generator and oracle rules | [NUMERICAL-DOCTRINE.md](NUMERICAL-DOCTRINE.md) |

## Development fleet

| Machine | OS | CPU | SIMD | Compiler | Validation role |
|---|---|---|---|---|---|
| Asus TUF A16 (Zen 4) | Windows 11 | Ryzen 7 7445HS | AVX-512 | clang-cl | AVX-512 native (`AVX3`, `AVX3_DL`, `AVX3_ZEN4`); every lower x86 tier by capping |
| MacBook Pro (Coffee Lake) | macOS 26 | i9-9880H | AVX2, FMA | AppleClang 21 | optional second AVX2 machine, which no release gate waits for; SSE4, SSSE3 and SSE2 by capping |
| MacBook Pro 2017 (Kaby Lake) | macOS 13 | i7-7820HQ | AVX2, FMA | AppleClang 15 | AVX2 native; SSE4, SSSE3 and SSE2 by capping |
| MacBook Pro 2012 (Ivy Bridge) | Linux Mint 22.3, glibc 2.39 | i7-3820QM | AVX; no AVX2, no FMA | clang 18, also GCC 13.3 | SSE4 as the native top tier; the non-FMA path at its real cost; a glibc baseline |
| Mac Mini | macOS 27 | Apple M1 | NEON, FMA | AppleClang 21 | NEON |

- **Verify the machine before interpreting a result** (`uname -m`,
  `sysctl -n machdep.cpu.brand_string`). The active tier and FMA depend on it.
- **Confirm the compiled target set** with
  `build/_deps/highway-build/hwy_list_targets`. Zen 4 has neither `AVX3_SPR` nor
  `AVX10_2`.
- Ivy Bridge needs a quiet bench only when the dd path or the table kernels
  change.

## Windows toolchains

| Compiler | Use it for | Limit |
|---|---|---|
| clang-cl | everything; the only source of Windows validation numbers | none; it dispatches `AVX3_ZEN4` |
| MSVC | consumer builds and strict diagnostics | stops at AVX2 |
| mingw-w64 GCC | the 128-bit tiers only | faults at AVX2 and above |

**corvus departs from the fleet's Windows default on purpose.** The other
projects use MSVC there. An MSVC build of corvus cannot validate or benchmark its
widest tier. clang-cl keeps the MSVC ABI, so its libraries still link with the
MSVC-built rest of the fleet. MSVC remains fully supported for consumers: it
passes every gate, and CI builds with it.

**Run clang-cl and MSVC from a vcvars64 environment**, so that `link.exe` and the
SDK's `rc.exe` resolve. `tools/sweep_tiers.ps1` defaults to clang-cl.

### Why MSVC stops at AVX2

Highway puts every AVX-512 target in `HWY_BROKEN_TARGETS` under MSVC, so an MSVC
build tops out at AVX2 while looking like a clean pass. Never make an AVX-512
claim from one. The entry (`HWY_BROKEN_MSVC` in `hwy/detect_targets.h`) cites a
2016 codegen bug and has no compiler-version limit.

corvus also applies the cap itself (`(HWY_AVX3|(HWY_AVX3-1))` in
`HWY_DISABLED_TARGETS`), so a change in Highway cannot silently widen an MSVC
build nobody validated. Every MSVC configure announces the cap: a `WARNING` at top
level, a `NOTICE` in a subproject.

`-DCORVUS_MSVC_UNBLOCK_AVX512=ON` lifts both caps through Highway's own `#ifndef`
hook. Leave it off for any published number, because upstream declares the path
untested. It is `PRIVATE` to the `corvus` target and needs no Highway rebuild:
`ChosenTarget::GetIndex` masks with the calling TU's own target set. CMake's
`MSVC` variable is also true for clang-cl, which Highway does not block, so the
option checks `CMAKE_CXX_COMPILER_ID` and warns when it does nothing.

### Why mingw GCC is refused above 128 bits

GCC 16.1 accesses the stack temporaries for 256- and 512-bit by-value vector
arguments and returns with aligned `vmovapd`, but allocates them with the ABI's
16-byte alignment (GCC PR 126741). Whether a binary faults depends on the call
chain, and no `-O` level or flag prevents it. It traps and never corrupts
silently, so a GCC run that completed gave valid numbers.

- Configure stops with a `FATAL_ERROR` if mingw GCC (or Cygwin or MSYS GCC, which
  share the ABI and are untested) would compile AVX2 or wider.
- The guard (`cmake/ToolchainGuard.cmake`) compiles a probe against Highway's own
  `HWY_TARGETS`, so a partial cap cannot pass as a full one:
  `"HWY_AVX3|HWY_AVX2"` still compiles `AVX3_DL`, `AVX3_ZEN4` and `AVX3_SPR`, and
  is refused.
- The cap that qualifies is
  `-DCORVUS_DISABLED_TARGETS="(HWY_AVX2|(HWY_AVX2-1))"`: AVX2 and everything more
  advanced, including targets a future Highway adds.
- `-DCORVUS_ALLOW_UNSUPPORTED_TOOLCHAIN=ON` turns the error into a warning.
- No fixed GCC release exists yet. #29 tracks adding a version condition.
- The guard keys on the compiler ID (`GNU`, `MSVC`), never on CMake's `MSVC` or
  `MINGW` variables, so clang-cl and GNU-driver clang pass untouched.

Run mingw-built tests from PowerShell, or put the WinLibs `mingw64/bin` first on
`PATH`. A Git Bash shell puts Git's own `libstdc++-6.dll` ahead of it, and the
mismatch crashes the test before it prints anything.

### Compiler floors and inherited flags

`cmake/CompilerFloor.cmake` holds two floors per compiler: an enforced one, fatal
at configure, and a supported one, below which it warns. For MSVC they are 19.38
(VS 2022 17.8) and 19.44 (17.14). The README lists the rest.

- MSVC has no switch to turn contraction off. Before 19.30, `/fp:precise` fused
  `a*b+c` whenever `/arch:AVX2` or higher was given, which would break the dd
  layer. The enforced floor covers this.
- **An inherited `/arch:`, `-march`, `-mcpu` or `-m<isa>` flag** raises the
  baseline of every Highway target: nothing below it is built, and SSE4 and SSSE3
  come out VEX-encoded. Configure names any such flag (`corvus_isa_flags` in
  `cmake/ToolchainGuard.cmake`).
- **icpx is unvalidated**, because no machine has it. It gets `-fno-fast-math`
  against its default `-fp-model=fast`, and `src/fp_guard.h` stops the build if
  that does not take.

## macOS toolchains

**Which Highway headers get compiled.** CMake passes Highway's directory as
`-isystem`, and compilers search `CPATH` and `-I` directories first, so another
Highway there replaces the one CMake chose. On macOS that is the default:
`/usr/bin/c++` is an `xcrun` shim that sets `CPATH=/usr/local/include` when no
sysroot is given, and that is the prefix of Homebrew on Intel and of a plain
source install. Any other prefix on `CPATH` or `-I` does the same.
`cmake/FindOrFetchHighway.cmake` has two defenses:

- Clang with the GNU driver gets the chosen directory as `-I`, which comes before
  `CPATH`, and `--system-header-prefix=hwy/`, so the headers stay system headers
  under `-Wpedantic -Werror`.
- Every compiler gets `CORVUS_HWY_EXPECTED`, the version in the chosen
  `hwy/base.h`, and `src/ops-inl.h` stops the build if the compiler opened another
  version. It cannot tell apart two trees with the same version.

If the build stops there, take the other Highway off `CPATH` or
`CMAKE_CXX_FLAGS`, or build with the one it finds. Two tests cover this:
`hwy_headers_tripwire` on every compiler, and `hwy_headers_order` with Clang and
Ninja or Makefiles, where the chosen directory is not one the compiler searches by
itself. The second therefore does not run on an Intel Mac with Homebrew's Highway.

**Cap Homebrew GCC below AVX10.2.** GCC 16 emits AVX10.2 mnemonics
(`vcvttpd2qqs`) that Apple's assembler rejects.
`-DCORVUS_DISABLED_TARGETS=HWY_AVX10_2` is enough. GCC on macOS is for diagnostics
only; validation numbers there come from AppleClang.

## Build detail

```sh
cmake --preset release -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

Without a preset: `cmake -B build -DCMAKE_BUILD_TYPE=Release -G Ninja`.

### Presets and build types

| Preset | Directory | Use |
|---|---|---|
| `release` | `build/` | benchmarks, accuracy validation, distribution |
| `debug` | `build-debug/` | debugger sessions |
| `rel-with-debug` | `build-relwithdebinfo/` | profiling with symbols |
| `sanitize` | `build-san/` | Debug with `CORVUS_SANITIZE=address;undefined` |
| `windows-clang-cl` | `build-clangcl/` | Release with clang-cl; the only preset that pins a generator (Ninja) |

Pass `-G Ninja` with every other preset. Unix Makefiles also works. Performance
and accuracy numbers come from Release builds only.

### Windows without a developer prompt

Neither compiler nor `link.exe` resolves outside a Visual Studio shell. This is
the non-interactive form; swap the compiler names for clang-cl:

```powershell
$vs = & "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe" -latest -property installationPath
cmd /c "call `"$vs\VC\Auxiliary\Build\vcvars64.bat`" && cmake -B build-msvc-ninja -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=cl -DCMAKE_CXX_COMPILER=cl && cmake --build build-msvc-ninja"
```

To time one TU's compile, use Ninja: touch one source file, confirm with
`ninja -n` that one edge is dirty, rebuild, and read `end_ms − start_ms` for that
edge from `.ninja_log`. MSBuild batches compiles and cannot give this.

### Options

| Option | Default | Effect |
|---|---|---|
| `CORVUS_BUILD_TESTS`, `CORVUS_BUILD_EXAMPLES` | on at top level | build the tests, the examples |
| `CORVUS_DEV_WARNINGS` | on at top level | `-Wall -Wextra -Wpedantic`; never exported |
| `CORVUS_WERROR` | off | warnings are errors; CI sets it |
| `CORVUS_DISABLED_TARGETS` | empty | caps the tiers compiled in |
| `CORVUS_SANITIZE` | empty | sanitizers, such as `address;undefined` |
| `CORVUS_ROUTE_CENSUS` | off | records kernel routes, for the census only |
| `CORVUS_MSVC_UNBLOCK_AVX512` | off | see "Why MSVC stops at AVX2" |
| `CORVUS_ALLOW_UNSUPPORTED_TOOLCHAIN` | off | see "Why mingw GCC is refused" |

### Floating-point flags

`CORVUS_FP_FLAGS` is `-fno-fast-math -ffp-contract=off` for GCC, Clang,
AppleClang, mingw and icpx, the same through `/clang:` for clang-cl, and
`/fp:precise` for MSVC. `-fno-fast-math` undoes a parent project's `-ffast-math`
or `/fp:fast`. It comes first because it also resets Clang's contraction setting.

`src/fp_guard.h` stops the build if fast-math survives: `__FAST_MATH__`,
`__FINITE_MATH_ONLY__` = 1, `_M_FP_FAST`, and GCC's `__ASSOCIATIVE_MATH__`,
`__RECIPROCAL_MATH__` and `__NO_SIGNED_ZEROS__`. Clang defines no macro for
`-fassociative-math` or `-freciprocal-math` given alone, so the flag is the only
defense there. Two tests check both halves: `fp_guard_override` (a fast flag, then
`CORVUS_FP_FLAGS`; the build must succeed) and `fp_guard_tripwire` (the fast flag
alone; the build must stop).

**To check that contraction is off, count instructions.** Comparing builds with
`-ffp-contract=off` and `fast` shows nothing on AppleClang and NEON: the kernels
issue `Mul` and `Add` as separate Highway calls, so Clang never sees an `a*b+c` to
fuse. Instead, the LLVM IR must hold no `llvm.fmuladd` and no `contract` flag, and
each TU's vector FMA count must equal its explicit `llvm.fma` calls, with no scalar
fused instruction. On arm64 this prints the scalar and vector counts per object:

```sh
for o in build/CMakeFiles/corvus.dir/src/*.o; do llvm-objdump -d --no-show-raw-insn $o | awk '{m=$2; sub(/\..*/,"",m); if (m~/^(fmadd|fmsub|fnmadd|fnmsub)$/) s++; if (m~/^(fmla|fmls)$/) v++} END{print s+0, v+0}'; done
```

This has been done for AppleClang on NEON. On clang-cl only the presence of the
flag on every TU is confirmed, and GCC and MSVC are unchecked.

### Highway

corvus uses a system Highway (1.4 or later) if `find_package(hwy)` finds one, and
otherwise fetches the pinned version, which needs the network on the first
configure. `CORVUS_HWY_PIN` in `cmake/FindOrFetchHighway.cmake` is the version the
accuracy audit ran against: change it only with a revalidation pass. A system
Highway of any other version configures with a warning.
`-DCMAKE_DISABLE_FIND_PACKAGE_hwy=ON` skips the system install.

## CMake standard

corvus is the reference implementation of the fleet's
[CMake House Style](https://github.com/OldCrow/standards/blob/main/CMAKE-HOUSE-STYLE.md).
The rules that matter most here:

- **Targets, not directories.** No directory-scope `include_directories`,
  `link_libraries` or global flags. Separate interface from build with
  `$<BUILD_INTERFACE:>` and `$<INSTALL_INTERFACE:>`.
- **What consumers inherit is PUBLIC on the target and survives export.** C++20
  travels as `target_compile_features(corvus PUBLIC cxx_std_20)`.
- **Warnings are PRIVATE and top-level only.** A consumer using FetchContent never
  inherits `-Werror`.
- The static library builds with `POSITION_INDEPENDENT_CODE`, for future Python
  bindings.
- The minimum CMake is 3.25, for `PROJECT_IS_TOP_LEVEL` and FetchContent's
  `SYSTEM`.
- `compile_commands.json` is exported at top level. clangd cannot model
  `foreach_target`'s self-inclusion, so spurious `N_SSE4` and `N_AVX3` diagnostics
  in kernel TUs are harmless.
- The `install` target exists only when Highway came from `find_package`.

## Per-tier validation recipe

**Names.** Highway calls AVX-512 "AVX3": `HWY_AVX3` and its `_DL`, `_ZEN4` and
`_SPR` variants. Expect that in build output, `active_target()` and
`CORVUS_DISABLED_TARGETS`.

**Capping.** Caps only remove tiers. Cap the whole AVX-512 family, `HWY_AVX10_2`
included: leaving it out works only while Highway's own compiler-version gate on
it holds.

**Assert the tier, never assume it.** With `CORVUS_EXPECT_TARGET=<name>` set, every
test and bench exits 2 before doing any work if dispatch landed on another tier.
Use it with every cap. A cap that does not bite otherwise leaves a green suite that
measured the wrong tier.

On macOS and Linux:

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
  CORVUS_EXPECT_TARGET="$TIER" ctest --test-dir build-cap --output-on-failure || break
done
```

The `break` matters. After a failed build the previous tier's binaries are still
in place, and the next run would measure them.

On Windows use `tools/sweep_tiers.ps1`, which does the same and stops at the first
failure. **Run it under `pwsh` (PowerShell 7 or later), never Windows PowerShell
5.1**, which silently drops the pipe-delimited caps, so that every "capped" run
builds the full target set. Read the note at the top of the script before editing
its `$gates` array.

**Never call `hwy::SupportedTargets()` after `limit_target()`** in a test, tool or
bench. In Highway 1.4.0 a bare call silently puts dispatch back on the CPU's best
target. `HWY_SUPPORTED_TARGETS` and `hwy::SupportedAndGeneratedTargets()` make the
same call; `HWY_DYNAMIC_DISPATCH` is safe. Read the targets before setting the
limit, and check `active_target()` after the work as well as before it. Library
users cannot reach this through corvus; USER-GUIDE §9 covers programs that use
Highway themselves. Recheck when the Highway pin moves.

### Route census

A separate build turns on the route markers, and its `hunt_probe` prints the
routes each row takes. NUMERICAL-DOCTRINE.md has the rule. On Windows, configure
from a vcvars64 shell:

```sh
cmake --preset windows-clang-cl -B build-census -DCORVUS_ROUTE_CENSUS=ON
cmake --build build-census --target hunt_probe
python tools/hunt/route_census.py --build build-census
```

The census build passes its gates like any other, but never ship it or take
numbers from it.

### Benchmarks

`bench_*` programs are not registered with ctest. Run them from a Release build on
a quiet machine, through `tools/quiet_bench.ps1` on Windows or
`tools/quiet_bench.sh` elsewhere, which wait for the machine to go quiet. Label any
number taken on a loaded machine as indicative wherever it is recorded.

## CI

Fleet-wide rules are in
[CI House Style](https://github.com/OldCrow/standards/blob/main/CI-HOUSE-STYLE.md).
Runner minutes are a budget even on a public repository, so every runner must
justify itself. `.github/workflows/ci.yml` has these jobs:

| Job | What only it covers |
|---|---|
| Linux x86-64 | the AVX2 to SSE2 sweep, sanitizers, an installed-package build against a system Highway, the release tarball |
| macOS arm64 | native NEON |
| Windows x86-64 | MSVC diagnostics with a multi-config generator; clang-cl; the mingw guard |
| macOS and Windows supported floors | Xcode 16.0 on macos-15; MSVC 19.44 on windows-2022 |
| Pre-commit | formatting and hygiene hooks on all files |

- **Linux** runs the tier sweep in one job, because a matrix would multiply setup
  and Highway builds. Its last step builds and tests a `git archive` of the tree,
  the only check that no shipped file depends on something `.gitattributes` keeps
  out of releases.
- **macOS arm64** makes two builds, because hosted Apple silicon varies: the same
  image has run on an M1 and on a core that dispatched `NEON_BF16`. The native
  build keeps `NEON_BF16` compiling and runs the gates unasserted. The build
  capped with `CORVUS_DISABLED_TARGETS="(HWY_NEON-1)"` and asserted as `NEON`
  gives the ULP report.
- **Windows with MSVC is toolchain coverage, not tier coverage.** It passes no
  `-G` on purpose, so it follows the runner's newest Visual Studio and exercises a
  multi-config generator. `AVX2` is stable there because Highway blocks more.
  Never add `CORVUS_MSVC_UNBLOCK_AVX512=ON`: the green result would read as AVX-512
  validation.
- **Windows with clang-cl** is a second build in the same job. It uses Visual
  Studio's bundled clang-cl, because each MSVC standard library requires a minimum
  Clang and the image's standalone LLVM fell behind it. It is capped at AVX2 and
  asserted, because hosted silicon may or may not have AVX-512.
- **AVX-512 is validated by hand** on the Zen 4 machine.
- **Triggers.** Documentation-only changes skip CI. A weekly scheduled run catches
  toolchain drift and reports a failure in an issue. A manual run on a branch is
  `gh workflow run ci.yml --ref <branch>`.
- **Deliberately absent:** required status checks, which would block direct pushes
  to `main`.
- **Caching** covers only the pinned Highway prefix and the pre-commit
  environments.
- **Workflow security.** `GITHUB_TOKEN` is read-only except in the job
  that files the canary issue, no `run:` block interpolates
  an event payload, every action is pinned by SHA with a version comment, and every
  checkout sets `persist-credentials: false`. `lint-workflows.yml` runs actionlint
  and zizmor, and Dependabot keeps the pins current.
