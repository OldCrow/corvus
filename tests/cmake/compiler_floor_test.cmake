# Script-mode test of the dependency floors (cmake/CompilerFloor.cmake):
# cmake -P, no compiler needed, so every CI leg checks each floor at its
# boundaries. Two parts: the pure verdict, then each compiler ID and the macOS
# checks end to end, by running this script again in a child cmake with the
# compiler variables set and reading what it printed.
include("${CMAKE_CURRENT_LIST_DIR}/../../cmake/CompilerFloor.cmake")

# Child mode: apply one case and exit.
if(DEFINED FLOOR_CASE)
  if(FLOOR_CASE STREQUAL "compiler")
    set(CMAKE_CXX_COMPILER_ID "${ID}")
    set(CMAKE_CXX_COMPILER_VERSION "${VER}")
    corvus_check_compiler_floors()
  else()
    set(APPLE TRUE)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "${TARGET}")
    set(CMAKE_HOST_SYSTEM_NAME Darwin)
    set(CMAKE_HOST_SYSTEM_VERSION "${HOST}")
    corvus_check_macos_floor()
  endif()
  return()
endif()

set(failures 0)
function(fail)
  message(SEND_ERROR ${ARGN})
  math(EXPR failures "${failures} + 1")
  set(failures ${failures} PARENT_SCOPE)
endfunction()

function(expect_verdict want version enforced supported)
  corvus_floor_verdict(got "${version}" ${enforced} ${supported})
  if(NOT got STREQUAL want)
    fail("verdict ${got}, expected ${want}, for ${version} against "
         "${enforced}/${supported}")
  endif()
  set(failures ${failures} PARENT_SCOPE)
endfunction()

# The two floors apart (MSVC) and equal (GCC), each side of each boundary.
expect_verdict(REJECT      19.37.33130 19.38 19.44)
expect_verdict(UNSUPPORTED 19.38.0     19.38 19.44)
expect_verdict(UNSUPPORTED 19.43.34808 19.38 19.44)
expect_verdict(OK          19.44.35230 19.38 19.44)
expect_verdict(OK          19.51.36231 19.38 19.44)
expect_verdict(REJECT      12.4.0      13.0  13.0)
expect_verdict(OK          13.0        13.0  13.0)
expect_verdict(OK          13.1.0      13.0  13.0)
# VERSION_LESS compares numerically per component, not as text.
expect_verdict(OK          100.0       17.0  17.0)

# <outcome> is FATAL, WARNING or SILENT; <args> are -D settings for the child.
function(expect_child outcome)
  list(JOIN ARGN " " what)
  set(defs "")
  foreach(arg IN LISTS ARGN)
    list(APPEND defs "-D${arg}")
  endforeach()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" ${defs} -P "${CMAKE_CURRENT_LIST_FILE}"
    RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
  string(APPEND out "${err}")
  if(out MATCHES "CMake Error")
    set(got FATAL)
  elseif(out MATCHES "CMake Warning")
    set(got WARNING)
  else()
    set(got SILENT)
  endif()
  if(got STREQUAL "FATAL" AND rc EQUAL 0)
    fail("${what}: an error was printed but the child exited 0")
  endif()
  if(NOT got STREQUAL outcome)
    fail("${what}: ${got}, expected ${outcome}. Output:\n${out}")
  endif()
  set(failures ${failures} PARENT_SCOPE)
endfunction()

# AppleClang: enforced 15 (Xcode 15), supported 16 (Xcode 16.0). It must not
# fall through to the Clang branch, where 15.0 would be fatal.
expect_child(FATAL   FLOOR_CASE=compiler ID=AppleClang VER=14.0.3.14030022)
expect_child(WARNING FLOOR_CASE=compiler ID=AppleClang VER=15.0.0.15000040)
expect_child(SILENT  FLOOR_CASE=compiler ID=AppleClang VER=16.0.0.16000026)
expect_child(SILENT  FLOOR_CASE=compiler ID=AppleClang VER=21.0.0)
# GCC: 13 both.
expect_child(FATAL   FLOOR_CASE=compiler ID=GNU VER=12.3.0)
expect_child(SILENT  FLOOR_CASE=compiler ID=GNU VER=13.1.0)
# Clang and clang-cl (both report Clang): 17 both.
expect_child(FATAL   FLOOR_CASE=compiler ID=Clang VER=16.0.6)
expect_child(SILENT  FLOOR_CASE=compiler ID=Clang VER=17.0.0)
expect_child(SILENT  FLOOR_CASE=compiler ID=Clang VER=22.1.3)
# MSVC: enforced 19.38 (VS 2022 17.8), supported 19.44 (17.14).
expect_child(FATAL   FLOOR_CASE=compiler ID=MSVC VER=19.37.32822)
expect_child(WARNING FLOOR_CASE=compiler ID=MSVC VER=19.38.33130)
expect_child(WARNING FLOOR_CASE=compiler ID=MSVC VER=19.43.34808)
expect_child(SILENT  FLOOR_CASE=compiler ID=MSVC VER=19.44.35230)
expect_child(SILENT  FLOOR_CASE=compiler ID=MSVC VER=19.51.36231)
# A compiler with no floor passes.
expect_child(SILENT  FLOOR_CASE=compiler ID=IntelLLVM VER=1.0)

# macOS: deployment target enforced 13.0, supported 15.0, checked only when
# set; host warning below Darwin 24 (macOS 15).
expect_child(FATAL   FLOOR_CASE=macos TARGET=12.0 HOST=24.0.0)
expect_child(WARNING FLOOR_CASE=macos TARGET=13.0 HOST=24.0.0)
expect_child(WARNING FLOOR_CASE=macos TARGET=14.7 HOST=24.0.0)
expect_child(SILENT  FLOOR_CASE=macos TARGET=15.0 HOST=24.0.0)
expect_child(SILENT  FLOOR_CASE=macos TARGET= HOST=25.1.0)
expect_child(WARNING FLOOR_CASE=macos TARGET= HOST=23.6.0)

if(failures GREATER 0)
  message(FATAL_ERROR "compiler_floor_test: ${failures} failure(s)")
endif()
message(STATUS "compiler_floor_test: all cases pass")
