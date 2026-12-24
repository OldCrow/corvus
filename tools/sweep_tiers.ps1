<#
.SYNOPSIS
    Per-tier native validation sweep (Windows), the PowerShell counterpart of
    the shell recipe in docs/ENVIRONMENT.md, "Per-tier validation recipe".

.DESCRIPTION
    Caps compilation to one SIMD tier at a time with CORVUS_DISABLED_TARGETS,
    rebuilds, and runs every ULP gate with CORVUS_EXPECT_TARGET set, so a cap
    that fails to bite is a hard failure instead of a green suite measuring
    the wrong tier.

    Caps only ever REMOVE targets, so the sweep starts below the machine's
    native ceiling. On the Ryzen box, run the uncapped build separately for
    the AVX3* tiers (the windows-clang-cl preset).

    The compiler is clang-cl, so run the script from a vcvars64 environment
    (docs/ENVIRONMENT.md). The other two Windows compilers do not work
    here. MSVC's Highway blocklist caps it at AVX2. mingw GCC miscompiles
    by-value vector calls at AVX2 and above (GCC PR 126741), so
    cmake/ToolchainGuard.cmake refuses it at this script's first tier.

    Aborts on the first configure, build, or gate failure. That matters: a
    build failure leaves the PREVIOUS tier's binaries in place, so continuing
    would re-measure the last tier under the new tier's name.

    Pass BOTH -CxxCompiler and -CCompiler consistent with the build dir's
    cached compilers, or point -BuildDir at a fresh directory. A compiler
    that differs from the cache makes CMake delete the cache mid-configure
    and re-detect from PATH -- the re-detect DROPS this script's
    -DCORVUS_DISABLED_TARGETS, so the tier binary silently compiles every
    target (observed 2026-08-29: cached clang-cl tree + the then-default
    -CCompiler gcc). The CORVUS_EXPECT_TARGET gate is what catches it.

.PARAMETER Tier
    Restrict the sweep to one tier (AVX2, SSE4, SSSE3, SSE2). Default: all.

.PARAMETER BuildDir
    Build directory, reused across iterations so Highway is built once.

    Needs PowerShell 7 (pwsh). Windows PowerShell 5.1 fails two ways: it
    drops the pipe-delimited CORVUS_DISABLED_TARGETS caps
    (docs/ENVIRONMENT.md), and it turns a native command's stderr into an
    error record, so under $ErrorActionPreference = "Stop" Highway's CMake
    deprecation warning aborts the first configure.

.EXAMPLE
    pwsh tools\sweep_tiers.ps1
    pwsh tools\sweep_tiers.ps1 -Tier SSE2
#>
#Requires -Version 7
[CmdletBinding()]
param(
  [ValidateSet("AVX2", "SSE4", "SSSE3", "SSE2")]
  [string[]] $Tier,
  [string] $BuildDir = "build-cap",
  # Highway's own CMakeLists enables C, so the C compiler must resolve too.
  [string] $CxxCompiler = "clang-cl",
  [string] $CCompiler = "clang-cl"
)

$ErrorActionPreference = "Stop"
$repo = Resolve-Path (Join-Path $PSScriptRoot "..")
$bd = if ([System.IO.Path]::IsPathRooted($BuildDir)) { $BuildDir }
      else { Join-Path $repo $BuildDir }

# Cap the WHOLE AVX-512 family including AVX10_2: leaving it out works only
# while HWY_BROKEN_AVX10_2's compiler-version gate holds, and that one expires.
$base = "HWY_AVX10_2|HWY_AVX3_SPR|HWY_AVX3_ZEN4|HWY_AVX3_DL|HWY_AVX3"
$caps = [ordered]@{
  "AVX2"  = $base
  "SSE4"  = "$base|HWY_AVX2"
  "SSSE3" = "$base|HWY_AVX2|HWY_SSE4"
  "SSE2"  = "$base|HWY_AVX2|HWY_SSE4|HWY_SSSE3"
}

# Dependency order, dd cores first: a foundation regression should fail
# under its own name, not a consumer's (same order as tests/CMakeLists.txt
# and the CI ULP report steps).
$gates = @(
  @{ exe = "test_exp_dd";   data = "exp_dd_reference.txt" },
  @{ exe = "test_log_dd";   data = "log_dd_reference.txt" },
  @{ exe = "test_dd_special"; data = "dd_special_reference.txt", "log1pmx_ulo_reference.txt", "expm1_dd_reference.txt" },
  # Each family's smoke / lane-mix test (no reference file) runs just before
  # its ULP gate, as in tests/CMakeLists.txt: the capped tiers are where the
  # tail and lane-mix paths differ, and the ULP gates alone skip them.
  @{ exe = "test_erf"; data = @() },
  @{ exe = "test_erf_ulp";  data = "erf_reference.txt" },
  @{ exe = "test_erfc"; data = @() },
  @{ exe = "test_erfc_ulp"; data = "erfc_reference.txt" },
  @{ exe = "test_lgamma"; data = @() },
  @{ exe = "test_lgamma_ulp"; data = "lgamma_reference.txt" },
  @{ exe = "test_erfinv"; data = @() },
  @{ exe = "test_erfinv_ulp"; data = "erfinv_reference.txt", "erfcinv_reference.txt" },
  @{ exe = "test_gamma"; data = @() },
  @{ exe = "test_gamma_ulp"; data = "gamma_p_reference.txt", "gamma_q_reference.txt" },
  @{ exe = "test_beta_smoke"; data = @() },
  @{ exe = "test_beta_ulp"; data = "beta_p_reference.txt", "beta_q_reference.txt" },
  @{ exe = "test_digamma_smoke"; data = @() },
  @{ exe = "test_digamma_ulp"; data = "digamma_reference.txt" },
  @{ exe = "test_trigamma_smoke"; data = @() },
  @{ exe = "test_trigamma_ulp"; data = "trigamma_reference.txt" },
  @{ exe = "test_gammainv_smoke"; data = @() },
  @{ exe = "test_gammainv_ulp"; data = "gammainv_p_reference.txt", "gammainv_q_reference.txt" },
  @{ exe = "test_betainv_smoke"; data = @() },
  @{ exe = "test_betainv_ulp"; data = "betainv_p_reference.txt", "betainv_q_reference.txt", "betainv_backward_reference.txt" },
  @{ exe = "test_bessel_smoke"; data = @() },
  @{ exe = "test_bessel_ulp"; data = "i0_reference.txt", "i1_reference.txt", "i0e_reference.txt", "i1e_reference.txt" },
  @{ exe = "test_lbeta_smoke"; data = @() },
  @{ exe = "test_lbeta_ulp"; data = "lbeta_reference.txt" },
  @{ exe = "test_trig_smoke"; data = @() },
  @{ exe = "test_trig_ulp"; data = "cos_reference.txt", "sin_reference.txt" },
  @{ exe = "test_exp_smoke"; data = @() },
  @{ exe = "test_exp_ulp"; data = "exp_reference.txt", "expm1_reference.txt" },
  @{ exe = "test_log_smoke"; data = @() },
  @{ exe = "test_log_ulp"; data = "log_reference.txt", "log1p_reference.txt", "log1pmx_reference.txt" },
  # #53 guard harness: no reference file; last, since it consumes every family.
  @{ exe = "test_guards"; data = @() },
  # v1.2.1 guard for the drivers' length-1 fast path: every span function.
  @{ exe = "test_span1"; data = @() },
  # v1.3.0 guard (#129): IEEE edges by exact bits on every path, and no
  # access outside a span. Every span function.
  @{ exe = "test_edge_paths"; data = @() },
  # v1.3.0 (#128): the run-time target limit moves dispatch and kernels.
  @{ exe = "test_target_limit"; data = @() },
  @{ exe = "test_fp_env"; data = @() },
  # v1.2.1 guard: a central band reads the same with the image's pages
  # trimmed and mapped (Windows; passes without running elsewhere).
  @{ exe = "test_masked_const"; data = @() }
)

$selected = if ($Tier) { $Tier } else { $caps.Keys }

foreach ($t in $selected) {
  Write-Host "`n===== tier $t =====" -ForegroundColor Cyan

  # Built as an array, not a backtick-continued command line: PowerShell does
  # NOT expand $variables on a continuation line in native-argument mode, so
  # the compiler would silently be configured as the literal "$CxxCompiler".
  $cfg = @(
    "-S", $repo, "-B", $bd, "-G", "Ninja",
    "-DCMAKE_BUILD_TYPE=Release",
    "-DCMAKE_C_COMPILER=$CCompiler",
    "-DCMAKE_CXX_COMPILER=$CxxCompiler",
    "-DCORVUS_DISABLED_TARGETS=$($caps[$t])"
  )
  cmake @cfg | Out-Null
  if ($LASTEXITCODE -ne 0) { throw "configure failed for tier $t" }

  cmake --build $bd
  if ($LASTEXITCODE -ne 0) { throw "build failed for tier $t" }

  $env:CORVUS_EXPECT_TARGET = $t
  try {
    foreach ($g in $gates) {
      # @(...) around the WHOLE pipeline, not just the input: PowerShell
      # unwraps a single-item pipeline result to a scalar STRING, and
      # splatting a string with @ below would then iterate its CHARACTERS
      # instead of passing it as one argument.
      $dataArgs = @(@($g.data) | ForEach-Object { Join-Path $repo "tests\data\$_" })
      & (Join-Path $bd "tests\$($g.exe).exe") @dataArgs
      if ($LASTEXITCODE -ne 0) { throw "$($g.exe) failed at tier $t (exit $LASTEXITCODE)" }
    }
  } finally {
    Remove-Item Env:\CORVUS_EXPECT_TARGET -ErrorAction SilentlyContinue
  }
}

Write-Host "`nall tiers passed" -ForegroundColor Green
