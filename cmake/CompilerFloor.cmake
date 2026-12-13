# Dependency floors: a supported floor and an enforced floor per item.
#
# The supported floor is what README states and CI builds at; an issue that
# reproduces only below it may be closed. The enforced floor is where
# configure stops. Between the two, configure warns and goes on. The table and
# the rule are fleet-wide (OldCrow/standards CMAKE-HOUSE-STYLE.md, "Compiler
# minimum-version guards: two floors"), decided for libstats v3.0.0 on
# 2026-12-12; this file follows libstats' libstats_check_compiler_floor().
#
# The decision is a pure function so that it runs in script mode
# (tests/cmake/compiler_floor_test.cmake) on every CI leg; only the calls in
# CMakeLists.txt need a real compiler.

# corvus_floor_verdict(<out> <version> <enforced> <supported>)
#
# <out> is one of:
#   OK           at or above the supported floor
#   UNSUPPORTED  at or above the enforced floor, below the supported one: warn
#   REJECT       below the enforced floor: fatal
function(corvus_floor_verdict out version enforced supported)
  if(version VERSION_LESS enforced)
    set(${out} REJECT PARENT_SCOPE)
  elseif(version VERSION_LESS supported)
    set(${out} UNSUPPORTED PARENT_SCOPE)
  else()
    set(${out} OK PARENT_SCOPE)
  endif()
endfunction()

# corvus_check_compiler_floor(<name> <enforced> <enforced_note>
#                             <supported> <supported_note>)
#
# Checks CMAKE_CXX_COMPILER_VERSION: FATAL_ERROR below <enforced>, WARNING
# below <supported>. The notes are appended to the version in the message,
# e.g. " (Xcode 15)" and ", Xcode 16".
function(corvus_check_compiler_floor name enforced enforced_note supported
         supported_note)
  corvus_floor_verdict(verdict "${CMAKE_CXX_COMPILER_VERSION}" ${enforced}
                       ${supported})
  if(verdict STREQUAL "REJECT")
    message(FATAL_ERROR
      "corvus requires ${name} ${enforced}+${enforced_note}; this is "
      "${name} ${CMAKE_CXX_COMPILER_VERSION}")
  elseif(verdict STREQUAL "UNSUPPORTED")
    message(WARNING
      "${name} ${CMAKE_CXX_COMPILER_VERSION} is below the supported floor "
      "(${supported}${supported_note}): it builds, but is unsupported")
  endif()
endfunction()

# corvus_check_compiler_floors(): the table, keyed on the compiler ID.
# AppleClang is tested before the Clang match, which would also take it.
# clang-cl reports the Clang ID and takes the Clang floors; real MSVC is keyed
# on its ID, never on the MSVC variable, which is true for clang-cl too.
# Other compilers (IntelLLVM) have no floor.
function(corvus_check_compiler_floors)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    corvus_check_compiler_floor("AppleClang" 15.0 " (Xcode 15)" 16.0 ", Xcode 16")
  elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    corvus_check_compiler_floor("GCC" 13.0 "" 13.0 "")
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    corvus_check_compiler_floor("Clang" 17.0 "" 17.0 "")
  elseif(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
    # 19.38 is Visual Studio 2022 17.8; 19.44 is 17.14, serviced until 2032.
    # The enforced floor also covers #16: before VS 2022 (19.30), /fp:precise
    # contracted a*b+c to FMA under /arch:AVX2 with no off switch, which
    # breaks the double-double layer's exactness proofs (docs/ENVIRONMENT.md).
    corvus_check_compiler_floor("MSVC" 19.38 " (Visual Studio 2022 17.8)"
                                19.44 ", Visual Studio 2022 17.14")
  endif()
endfunction()

# corvus_check_macos_floor(): the deployment target only when it is set, and
# never forced (a forced target warns at link time against dependencies built
# for the host, such as a Homebrew Highway). Runs after project():
# CMAKE_HOST_SYSTEM_VERSION is empty before it.
set(CORVUS_MIN_MACOS_DEPLOYMENT_TARGET "13.0")
set(CORVUS_SUPPORTED_MACOS "15.0")
function(corvus_check_macos_floor)
  if(NOT APPLE)
    return()
  endif()
  if(NOT "${CMAKE_OSX_DEPLOYMENT_TARGET}" STREQUAL "")
    corvus_floor_verdict(verdict "${CMAKE_OSX_DEPLOYMENT_TARGET}"
      ${CORVUS_MIN_MACOS_DEPLOYMENT_TARGET} ${CORVUS_SUPPORTED_MACOS})
    if(verdict STREQUAL "REJECT")
      message(FATAL_ERROR
        "corvus requires CMAKE_OSX_DEPLOYMENT_TARGET >= "
        "${CORVUS_MIN_MACOS_DEPLOYMENT_TARGET}; got "
        "${CMAKE_OSX_DEPLOYMENT_TARGET}")
    elseif(verdict STREQUAL "UNSUPPORTED")
      message(WARNING
        "macOS deployment target ${CMAKE_OSX_DEPLOYMENT_TARGET} is below the "
        "supported floor (${CORVUS_SUPPORTED_MACOS}): it builds, but is "
        "unsupported")
    endif()
  endif()
  # Darwin 24 is macOS 15. A host below it builds for its own release unless
  # told otherwise.
  if(CMAKE_HOST_SYSTEM_NAME STREQUAL "Darwin"
     AND CMAKE_HOST_SYSTEM_VERSION VERSION_LESS 24.0)
    message(WARNING
      "This macOS host (Darwin ${CMAKE_HOST_SYSTEM_VERSION}) is below the "
      "supported floor (macOS ${CORVUS_SUPPORTED_MACOS}): it builds, but is "
      "unsupported")
  endif()
endfunction()
