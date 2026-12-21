# Script-mode test of the #36 toolchain verdict: cmake -P, no compiler needed,
# so every CI leg exercises the Windows decisions. The probe that feeds
# WIDE_TARGETS needs a real compiler and is covered by the configure-only
# mingw steps in the Windows CI job.
include("${CMAKE_CURRENT_LIST_DIR}/../../cmake/ToolchainGuard.cmake")

set(failures 0)
function(expect want)
  corvus_toolchain_verdict(got ${ARGN})
  if(NOT got STREQUAL want)
    message(SEND_ERROR "verdict ${got}, expected ${want}, for: ${ARGN}")
    math(EXPR failures "${failures} + 1")
    set(failures ${failures} PARENT_SCOPE)
  endif()
endfunction()

# mingw GCC: rejected only while 256-bit+ targets are compiled in.
expect(MINGW_REJECT     SYSTEM_NAME Windows COMPILER_ID GNU WIDE_TARGETS TRUE)
expect(OK               SYSTEM_NAME Windows COMPILER_ID GNU WIDE_TARGETS FALSE)
expect(MINGW_OVERRIDDEN SYSTEM_NAME Windows COMPILER_ID GNU WIDE_TARGETS TRUE
                        ALLOW_UNSUPPORTED ON)
expect(OK               SYSTEM_NAME Windows COMPILER_ID GNU WIDE_TARGETS FALSE
                        ALLOW_UNSUPPORTED ON)
expect(MINGW_REJECT     SYSTEM_NAME CYGWIN  COMPILER_ID GNU WIDE_TARGETS TRUE)
expect(MINGW_REJECT     SYSTEM_NAME MSYS    COMPILER_ID GNU WIDE_TARGETS TRUE)
# A failed probe is not a cap: PROBE_FAILED is truthy and must reject.
expect(MINGW_REJECT     SYSTEM_NAME Windows COMPILER_ID GNU WIDE_TARGETS PROBE_FAILED)

# GCC off Windows is the primary supported toolchain, wide targets and all.
expect(OK SYSTEM_NAME Linux  COMPILER_ID GNU WIDE_TARGETS TRUE)
expect(OK SYSTEM_NAME Darwin COMPILER_ID GNU WIDE_TARGETS TRUE)

# Clang on Windows — clang-cl and the GNU driver both report "Clang" — is the
# supported path and must never be caught, whatever else is set.
expect(OK SYSTEM_NAME Windows COMPILER_ID Clang WIDE_TARGETS TRUE)
expect(OK SYSTEM_NAME Windows COMPILER_ID Clang WIDE_TARGETS TRUE MSVC_UNBLOCK ON)
expect(OK SYSTEM_NAME Darwin  COMPILER_ID AppleClang WIDE_TARGETS TRUE)

# Real MSVC: capped unless explicitly unblocked; the mingw override is unrelated.
expect(MSVC_CAP       SYSTEM_NAME Windows COMPILER_ID MSVC)
expect(MSVC_CAP       SYSTEM_NAME Windows COMPILER_ID MSVC ALLOW_UNSUPPORTED ON)
expect(MSVC_UNBLOCKED SYSTEM_NAME Windows COMPILER_ID MSVC MSVC_UNBLOCK ON)

# #131 (audit F6): flags that raise every target's ISA baseline.
function(expect_isa want flags)
  corvus_isa_flags(got "${flags}")
  if(NOT "${got}" STREQUAL "${want}")
    message(SEND_ERROR "ISA flags [${got}], expected [${want}], for: ${flags}")
    math(EXPR failures "${failures} + 1")
    set(failures ${failures} PARENT_SCOPE)
  endif()
endfunction()

expect_isa("" "")
expect_isa("" "/DWIN32 /D_WINDOWS /EHsc")                 # CMake's MSVC default
expect_isa("" "/arch:SSE2 -march=x86-64 -march=armv8-a")  # the baselines
expect_isa("" "-mno-avx -mno-avx2 -mfpmath=sse -mtune=native -msse2")
expect_isa("/arch:AVX2" "/DWIN32 /D_WINDOWS /EHsc /arch:AVX2")
expect_isa("-arch:AVX512" "-arch:AVX512")
expect_isa("-march=native" "-O2 -march=native")
expect_isa("-march=x86-64-v3" "-march=x86-64-v3")         # not the baseline
expect_isa("-march=haswell" "/clang:-march=haswell")      # clang-cl spelling
expect_isa("-mcpu=apple-m1" "-mcpu=apple-m1")
expect_isa("-mavx2;-mfma" "-mavx2 -mfma -O3")
expect_isa("-msse4.2" "-msse4.2")
expect_isa("-mavx512f" "-O2;-mavx512f")                    # a CMake list
expect_isa("-mssse3" "-mssse3")

# #131 (audit F10): only the pin itself is PIN.
function(expect_pin want found)
  corvus_highway_pin_verdict(got "${found}" 1.4.0)
  if(NOT got STREQUAL want)
    message(SEND_ERROR "pin verdict ${got}, expected ${want}, for ${found}")
    math(EXPR failures "${failures} + 1")
    set(failures ${failures} PARENT_SCOPE)
  endif()
endfunction()

expect_pin(PIN   1.4.0)
expect_pin(PIN   1.4)        # CMake reads a missing component as 0
expect_pin(OTHER 1.4.1)
expect_pin(OTHER 1.5.0)
expect_pin(OTHER 1.3.0)

if(failures)
  message(FATAL_ERROR "toolchain guard: ${failures} verdict(s) wrong")
endif()
message(STATUS "toolchain guard: all verdicts as expected")
