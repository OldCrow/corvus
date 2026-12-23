# Audit probes (docs/PLACEMENT-SIMD-THREADING-AUDIT.md, #132). A standalone
# project that builds corvus from this checkout as a subproject:
#
#   cmake -S tools/audit -B build-audit -DCMAKE_BUILD_TYPE=Release
#   cmake --build build-audit
#
# Pass CORVUS_DISABLED_TARGETS as for the main build to cap the tier. On
# Windows use clang-cl from a vcvars64 environment (AGENTS.md).
cmake_minimum_required(VERSION 3.25)
project(corvus_audit LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CORVUS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(CORVUS_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
# An installed Highway is an imported target, visible by default only in the
# subdirectory that finds it; the probes below link hwy::hwy from here.
set(CMAKE_FIND_PACKAGE_TARGETS_GLOBAL ON)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../.. corvus)

find_package(Threads REQUIRED)
foreach(probe edge_probe conc_probe)
  add_executable(${probe} ${probe}.cpp)
  # The probes select tiers through Highway's test hooks, so they need its
  # headers and library directly, not only through corvus.
  target_link_libraries(${probe} PRIVATE corvus::corvus hwy::hwy
                                         Threads::Threads)
endforeach()
