# Prefer an installed Highway; fall back to fetching a pinned version.
# Sets CORVUS_HWY_PROVIDER to "system" or "fetched".
#
# Version floor matches the accuracy-audit pin below: every accuracy
# claim was validated against Highway 1.4.x, and older system Highway
# (e.g. Ubuntu's libhwy-dev 1.0.x) predates parts of the surface the
# facade has needed over time (the floor was originally established on
# hn::ReduceMax, removed from the facade at #10; the audited pin, not
# any single op, is what the floor protects). Better to fall back to
# the fetched pin than to accept any system version. Bump the floor
# together with the pin and a revalidation pass, here and in
# cmake/corvus-config.cmake.in's find_dependency.

# The version every accuracy bound was measured against. A system Highway
# at the floor but not this version is accepted with a warning (#131,
# CMakeLists.txt beside the toolchain guard).
set(CORVUS_HWY_PIN 1.4.0)

find_package(hwy 1.4 CONFIG QUIET)

if(hwy_FOUND)
  set(CORVUS_HWY_PROVIDER "system")
  message(STATUS "corvus: using system Highway ${hwy_VERSION}")
  get_target_property(CORVUS_HWY_INCLUDE_DIRS hwy::hwy INTERFACE_INCLUDE_DIRECTORIES)
else()
  include(FetchContent)
  set(HWY_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
  set(HWY_ENABLE_EXAMPLES OFF CACHE BOOL "" FORCE)
  set(HWY_ENABLE_CONTRIB ON CACHE BOOL "" FORCE)
  set(HWY_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
  set(HWY_FORCE_STATIC_LIBS ON CACHE BOOL "" FORCE)
  set(BUILD_TESTING OFF CACHE BOOL "" FORCE)

  # Pin matches the version the accuracy audit was validated against
  # (docs/ACCURACY.md); bump only together with a revalidation pass.
  # SYSTEM: fetched Highway headers must not trip our -Wpedantic -Werror
  # (installed Highway is an imported target and gets this implicitly).
  FetchContent_Declare(highway
    GIT_REPOSITORY https://github.com/google/highway.git
    GIT_TAG        ${CORVUS_HWY_PIN}
    GIT_SHALLOW    TRUE
    SYSTEM)
  FetchContent_MakeAvailable(highway)
  set(CORVUS_HWY_PROVIDER "fetched")
  set(CORVUS_HWY_INCLUDE_DIRS "${highway_SOURCE_DIR}")
  message(STATUS "corvus: fetched Highway ${CORVUS_HWY_PIN} via FetchContent")
endif()

if(TARGET hwy AND NOT TARGET hwy::hwy)
  add_library(hwy::hwy ALIAS hwy)
endif()

# The headers the compiler opens must be the ones chosen above (#140). CMake
# passes them as -isystem, and compilers search CPATH and -I directories
# first, so another Highway there wins. On macOS that is the default:
# /usr/bin/c++ is an xcrun shim that sets CPATH=/usr/local/include when no
# sysroot is given.
#
# Clang (GNU driver): a command-line -I comes before CPATH, and
# --system-header-prefix keeps hwy/ headers system headers, so they do not
# trip -Wpedantic -Werror (#62). SYSTEM FALSE because clang drops an -I that
# repeats an -isystem. The -I is an option, not an include directory, because
# CMake omits directories it considers implicit, /usr/local/include among
# them. GCC and MSVC have no equivalent; the check below covers them.
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang"
   AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "GNU")
  get_target_property(_corvus_hwy_target hwy::hwy ALIASED_TARGET)
  if(NOT _corvus_hwy_target)
    set(_corvus_hwy_target hwy::hwy)
  endif()
  set_target_properties(${_corvus_hwy_target} PROPERTIES SYSTEM FALSE)
  foreach(_dir IN LISTS CORVUS_HWY_INCLUDE_DIRS)
    set_property(TARGET ${_corvus_hwy_target} APPEND PROPERTY
      INTERFACE_COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CXX>:-I${_dir}>")
  endforeach()
  set_property(TARGET ${_corvus_hwy_target} APPEND PROPERTY
    INTERFACE_COMPILE_OPTIONS
    "$<$<COMPILE_LANGUAGE:CXX>:--system-header-prefix=hwy/>")
  unset(_corvus_hwy_target)
endif()

# Every compiler: CORVUS_HWY_EXPECTED is the version of the chosen headers,
# and src/ops-inl.h stops the build if the compiler opened another. Read from
# the header, not from the pin or hwy_VERSION: a parent project that declares
# its own `highway` FetchContent supplies whatever version it likes.
set(CORVUS_HWY_EXPECTED "")
foreach(_dir IN LISTS CORVUS_HWY_INCLUDE_DIRS)
  if(EXISTS "${_dir}/hwy/base.h")
    file(READ "${_dir}/hwy/base.h" _base)
    if(_base MATCHES "#define HWY_MAJOR ([0-9]+)")
      set(_major ${CMAKE_MATCH_1})
      if(_base MATCHES "#define HWY_MINOR ([0-9]+)")
        set(_minor ${CMAKE_MATCH_1})
        if(_base MATCHES "#define HWY_PATCH ([0-9]+)")
          math(EXPR CORVUS_HWY_EXPECTED
            "${_major} * 1000000 + ${_minor} * 1000 + ${CMAKE_MATCH_1}")
        endif()
      endif()
    endif()
    break()
  endif()
endforeach()
unset(_base)
if(NOT CORVUS_HWY_EXPECTED)
  message(WARNING
    "corvus: no Highway version found in hwy/base.h under "
    "[${CORVUS_HWY_INCLUDE_DIRS}]; the build cannot check that it compiles "
    "against the Highway chosen here (#140).")
endif()
