# Apply the same dev warnings as the library (CORVUS_WARN_FLAGS from the
# top-level lists; empty unless CORVUS_DEV_WARNINGS). CORVUS_FP_FLAGS too
# (#78 I-5): these targets only call the public API, but the harness's own
# arithmetic -- ULP distances, real-error residuals -- should not change
# with the compiler's contraction or fast-math default.
function(corvus_test_target name)
  target_link_libraries(${name} PRIVATE corvus::corvus)
  target_compile_options(${name} PRIVATE ${CORVUS_WARN_FLAGS} ${CORVUS_FP_FLAGS})
endfunction()

# A test that compiles an INTERNAL kernel header instead of linking the public
# API: it needs Highway and the source root directly, plus the same
# target-selection defines the library gets (see CORVUS_HWY_TARGET_DEFS).
function(corvus_kernel_test_target name)
  # corvus::corvus for expect_target.h (active_target); hwy::hwy because the
  # test compiles kernel headers itself.
  target_link_libraries(${name} PRIVATE corvus::corvus hwy::hwy)
  target_include_directories(${name} PRIVATE
    ${PROJECT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR})
  target_compile_definitions(${name} PRIVATE ${CORVUS_HWY_TARGET_DEFS})
  target_compile_features(${name} PRIVATE cxx_std_20)
  # CORVUS_FP_FLAGS matters here specifically: this target compiles kernel
  # code, so it must get the same no-contraction guarantee as the library or
  # it measures a different program than the one that ships.
  target_compile_options(${name} PRIVATE ${CORVUS_WARN_FLAGS} ${CORVUS_FP_FLAGS})
endfunction()

# Registration order is DEPENDENCY order, not development order: ctest runs
# serially in this order, so when a shared core regresses, the first failure
# names the core rather than one of its consumers. Foundations (exp_dd,
# log_dd, then the dd_special primitives built on them), then the function
# families in the order they consume each other (erfc reuses erf's table;
# erfinv reuses erfc's core and tail; gamma reuses all of them plus
# Log1pmxDd/Expm1Dd from dd_special).

# tools/hunt's evaluator (#82, T5): a public-API probe, not a test.
add_executable(hunt_probe hunt_probe.cpp)
corvus_test_target(hunt_probe)
# src/route_census.h in a census build (#82 T7).
target_include_directories(hunt_probe PRIVATE ${PROJECT_SOURCE_DIR})

# #82 T6: the docs' bound claims against tests/data/bounds.txt, the table the
# ULP gates are held to (CheckBound in ulp_utils.h). tools/ is not in release
# tarballs (.gitattributes), so the test exists only in a repo checkout.
find_package(Python3 COMPONENTS Interpreter)
if(NOT EXISTS ${PROJECT_SOURCE_DIR}/tools/claims_check.py)
  message(STATUS "corvus: tools/ absent (release tarball); the claims_check test is skipped")
elseif(Python3_Interpreter_FOUND)
  add_test(NAME claims_check
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/claims_check.py)
else()
  message(STATUS "corvus: no Python 3 interpreter; the claims_check test is skipped")
endif()

# #36: the Windows toolchain verdicts, in script mode so every leg runs them.
add_test(NAME toolchain_guard
  COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/toolchain_guard_test.cmake)

# The dependency floors at their boundaries, in script mode like the above.
add_test(NAME compiler_floor
  COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/compiler_floor_test.cmake)

# #78: the fast-math override and its tripwire (tests/fp_guard_probe.cpp).
# The compiler's fast-math spelling goes first, where a parent project's
# CMAKE_CXX_FLAGS would put it. MSVC covers clang-cl.
if(MSVC)
  set(corvus_fast_math_flag /fp:fast)
else()
  set(corvus_fast_math_flag -ffast-math)
endif()
# CORVUS_FP_FLAGS after it must silence the guard. Built in ALL, so an
# override that stops working breaks the build.
add_executable(fp_guard_override fp_guard_probe.cpp)
target_include_directories(fp_guard_override PRIVATE ${PROJECT_SOURCE_DIR})
target_compile_options(fp_guard_override PRIVATE
  ${corvus_fast_math_flag} ${CORVUS_FP_FLAGS})
add_test(NAME fp_guard_override COMMAND fp_guard_override)
# Without them the guard must fire. Built only by its test, which passes on
# the #error text, so a build failing for any other reason does not pass.
# The lock keeps a parallel ctest from running two builds in one directory.
add_executable(fp_guard_tripwire EXCLUDE_FROM_ALL fp_guard_probe.cpp)
target_include_directories(fp_guard_tripwire PRIVATE ${PROJECT_SOURCE_DIR})
target_compile_options(fp_guard_tripwire PRIVATE ${corvus_fast_math_flag})
add_test(NAME fp_guard_tripwire
  COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
          --target fp_guard_tripwire --config $<CONFIG>)
set_tests_properties(fp_guard_tripwire PROPERTIES
  PASS_REGULAR_EXPRESSION "corvus: value-unsafe floating-point mode"
  RESOURCE_LOCK corvus_build_dir)

# #140: the chosen Highway's headers against a planted one of another version
# (tests/planted_highway). Planted in front of everything, it must stop
# the build on src/ops-inl.h's #error, on every compiler. The probes compile
# like a kernel test but link only Highway, not corvus: the tripwire's build
# would otherwise bring the whole library up to date first.
function(corvus_hwy_probe_target name)
  target_link_libraries(${name} PRIVATE hwy::hwy)
  target_include_directories(${name} PRIVATE ${PROJECT_SOURCE_DIR})
  target_compile_definitions(${name} PRIVATE ${CORVUS_HWY_TARGET_DEFS})
  target_compile_features(${name} PRIVATE cxx_std_20)
  target_compile_options(${name} PRIVATE ${CORVUS_WARN_FLAGS} ${CORVUS_FP_FLAGS})
endfunction()
if(CORVUS_HWY_EXPECTED)
  add_executable(hwy_headers_tripwire EXCLUDE_FROM_ALL hwy_headers_probe.cpp)
  corvus_hwy_probe_target(hwy_headers_tripwire)
  target_include_directories(hwy_headers_tripwire BEFORE PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/planted_highway)
  add_test(NAME hwy_headers_tripwire
    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
            --target hwy_headers_tripwire --config $<CONFIG>)
  set_tests_properties(hwy_headers_tripwire PROPERTIES
    PASS_REGULAR_EXPRESSION "corvus: these Highway headers are not the ones"
    RESOURCE_LOCK corvus_build_dir)
endif()
# Planted on CPATH, it must lose to the chosen headers. Clang only (GCC has no
# way to put them first), and only where the chosen directory is not one the
# compiler searches by itself: clang can then ignore the -I that puts it first.
# Built in ALL, so a search order that stops working breaks the build. The
# launcher property needs Ninja or Makefiles.
set(corvus_hwy_implicit FALSE)
foreach(dir IN LISTS CORVUS_HWY_INCLUDE_DIRS)
  if(dir IN_LIST CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES)
    set(corvus_hwy_implicit TRUE)
  endif()
endforeach()
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang"
   AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "GNU"
   AND CMAKE_GENERATOR MATCHES "Ninja|Makefiles"
   AND NOT corvus_hwy_implicit)
  add_executable(hwy_headers_order hwy_headers_probe.cpp)
  corvus_hwy_probe_target(hwy_headers_order)
  set_target_properties(hwy_headers_order PROPERTIES CXX_COMPILER_LAUNCHER
    "${CMAKE_COMMAND};-E;env;CPATH=${CMAKE_CURRENT_SOURCE_DIR}/planted_highway")
  add_test(NAME hwy_headers_order COMMAND hwy_headers_order)
endif()

add_executable(test_exp_dd test_exp_dd.cpp)
corvus_kernel_test_target(test_exp_dd)
add_test(NAME exp_dd
  COMMAND test_exp_dd ${CMAKE_CURRENT_SOURCE_DIR}/data/exp_dd_reference.txt)

add_executable(test_log_dd test_log_dd.cpp)
corvus_kernel_test_target(test_log_dd)
add_test(NAME log_dd
  COMMAND test_log_dd ${CMAKE_CURRENT_SOURCE_DIR}/data/log_dd_reference.txt)

add_executable(test_dd_special test_dd_special.cpp)
corvus_kernel_test_target(test_dd_special)
add_test(NAME dd_special
  COMMAND test_dd_special
  ${CMAKE_CURRENT_SOURCE_DIR}/data/dd_special_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/log1pmx_ulo_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/expm1_dd_reference.txt)

add_executable(test_erf test_erf.cpp)
corvus_test_target(test_erf)
add_test(NAME erf COMMAND test_erf)

add_executable(bench_erf bench_erf.cpp)
corvus_test_target(bench_erf)
# Deliberately not registered with ctest: run manually on a quiet machine.

add_executable(test_erf_ulp test_erf_ulp.cpp)
corvus_test_target(test_erf_ulp)
add_test(NAME erf_ulp
  COMMAND test_erf_ulp ${CMAKE_CURRENT_SOURCE_DIR}/data/erf_reference.txt)

add_executable(test_erfc test_erfc.cpp)
corvus_test_target(test_erfc)
add_test(NAME erfc COMMAND test_erfc)

add_executable(test_erfc_ulp test_erfc_ulp.cpp)
corvus_test_target(test_erfc_ulp)
add_test(NAME erfc_ulp
  COMMAND test_erfc_ulp ${CMAKE_CURRENT_SOURCE_DIR}/data/erfc_reference.txt)

add_executable(bench_erfc bench_erfc.cpp)
corvus_test_target(bench_erfc)
# Deliberately not registered with ctest: run manually on a quiet machine.

add_executable(test_lgamma test_lgamma.cpp)
corvus_test_target(test_lgamma)
add_test(NAME lgamma COMMAND test_lgamma)

add_executable(test_lgamma_ulp test_lgamma_ulp.cpp)
corvus_test_target(test_lgamma_ulp)
add_test(NAME lgamma_ulp
  COMMAND test_lgamma_ulp ${CMAKE_CURRENT_SOURCE_DIR}/data/lgamma_reference.txt)

add_executable(bench_lgamma bench_lgamma.cpp)
corvus_test_target(bench_lgamma)
# Deliberately not registered with ctest: run manually on a quiet machine.

# Per-component lgamma cost attribution (#30). Kernel-test build (compiles
# lgamma-inl.h itself); a profiling instrument, not a family bench — it is
# NOT in the quiet_bench default target list, pass it via -Targets.
add_executable(bench_lgamma_components bench_lgamma_components.cpp)
corvus_kernel_test_target(bench_lgamma_components)
add_executable(bench_igamma_components bench_igamma_components.cpp)
corvus_kernel_test_target(bench_igamma_components)
# Deliberately not registered with ctest: run manually on a quiet machine.

add_executable(test_erfinv test_erfinv.cpp)
corvus_test_target(test_erfinv)
add_test(NAME erfinv COMMAND test_erfinv)

add_executable(test_erfinv_ulp test_erfinv_ulp.cpp)
corvus_test_target(test_erfinv_ulp)
add_test(NAME erfinv_ulp
  COMMAND test_erfinv_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/erfinv_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/erfcinv_reference.txt)

add_executable(bench_erfinv bench_erfinv.cpp)
corvus_test_target(bench_erfinv)
# Deliberately not registered with ctest: run manually on a quiet machine.

add_executable(test_gamma test_gamma.cpp)
corvus_test_target(test_gamma)
add_test(NAME gamma COMMAND test_gamma)

add_executable(test_gamma_ulp test_gamma_ulp.cpp)
corvus_test_target(test_gamma_ulp)
# Links the public API, but re-derives the kernel's region routing from
# src/gamma_data.h so the two cannot drift apart — hence the source root.
target_include_directories(test_gamma_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME gamma_ulp
  COMMAND test_gamma_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/gamma_p_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/gamma_q_reference.txt)

add_executable(bench_gamma bench_gamma.cpp)
corvus_test_target(bench_gamma)
# Deliberately not registered with ctest: run manually on a quiet machine.

add_executable(test_beta_smoke test_beta_smoke.cpp)
corvus_test_target(test_beta_smoke)
add_test(NAME beta COMMAND test_beta_smoke)

add_executable(test_beta_ulp test_beta_ulp.cpp)
corvus_test_target(test_beta_ulp)
# Links the public API, but re-derives the kernel's region routing from
# src/beta_data.h so the two cannot drift apart — hence the source root.
target_include_directories(test_beta_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME beta_ulp
  COMMAND test_beta_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/beta_p_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/beta_q_reference.txt)

add_executable(bench_beta bench_beta.cpp)
corvus_test_target(bench_beta)
# Links the public API, but re-derives the kernel's region routing from
# src/beta_data.h so the two cannot drift apart — hence the source root.
target_include_directories(bench_beta PRIVATE ${PROJECT_SOURCE_DIR})
# Deliberately not registered with ctest: run manually on a quiet machine.

# digamma consumes only the dd cores and log_dd, both registered above, so its
# dependency position is the end of the list.
add_executable(test_digamma_smoke test_digamma_smoke.cpp)
corvus_test_target(test_digamma_smoke)
add_test(NAME digamma COMMAND test_digamma_smoke)

add_executable(test_digamma_ulp test_digamma_ulp.cpp)
corvus_test_target(test_digamma_ulp)
add_test(NAME digamma_ulp
  COMMAND test_digamma_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/digamma_reference.txt)

add_executable(bench_digamma bench_digamma.cpp)
corvus_test_target(bench_digamma)
# Builds its point sets from the kernel's own region constants in
# src/digamma_data.h so the two cannot drift apart — hence the source root.
target_include_directories(bench_digamma PRIVATE ${PROJECT_SOURCE_DIR})
# Deliberately not registered with ctest: run manually on a quiet machine.

# trigamma consumes only the dd cores (no log_dd, no lgamma/gamma/beta cores),
# all registered above, so its dependency position is the end of the list.
add_executable(test_trigamma_smoke test_trigamma_smoke.cpp)
corvus_test_target(test_trigamma_smoke)
add_test(NAME trigamma COMMAND test_trigamma_smoke)

add_executable(test_trigamma_ulp test_trigamma_ulp.cpp)
corvus_test_target(test_trigamma_ulp)
# Links the public API, but re-derives the kernel's region routing from
# src/trigamma_data.h so the two cannot drift apart — hence the source root.
target_include_directories(test_trigamma_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME trigamma_ulp
  COMMAND test_trigamma_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/trigamma_reference.txt)

add_executable(bench_trigamma bench_trigamma.cpp)
corvus_test_target(bench_trigamma)
# Builds its point sets from the kernel's own region constants in
# src/trigamma_data.h so the two cannot drift apart — hence the source root.
target_include_directories(bench_trigamma PRIVATE ${PROJECT_SOURCE_DIR})
# Deliberately not registered with ctest: run manually on a quiet machine.

# gammainv consumes EVERYTHING above — the dd cores, log_dd/exp_dd, lgamma,
# erfinv's erfcinv core and all four of gamma's region cores — so its
# dependency position is the very end of the list.
add_executable(test_gammainv_smoke test_gammainv_smoke.cpp)
corvus_test_target(test_gammainv_smoke)
add_test(NAME gammainv COMMAND test_gammainv_smoke)

add_executable(test_gammainv_ulp test_gammainv_ulp.cpp)
corvus_test_target(test_gammainv_ulp)
# Links the public API, but re-derives the kernel's regime thresholds from
# src/gammainv_data.h so the two cannot drift apart — hence the source root.
target_include_directories(test_gammainv_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME gammainv_ulp
  COMMAND test_gammainv_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/gammainv_p_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/gammainv_q_reference.txt)

add_executable(bench_gammainv bench_gammainv.cpp)
corvus_test_target(bench_gammainv)
# Builds its point sets from the kernel's own regime constants in
# src/gammainv_data.h so the two cannot drift apart — hence the source root.
target_include_directories(bench_gammainv PRIVATE ${PROJECT_SOURCE_DIR})
# Deliberately not registered with ctest: run manually on a quiet machine.

# betainv consumes everything gammainv does PLUS all four of beta's region
# cores, the shared cpsi machinery and gammainv's own seed functions, so its
# dependency position is after gammainv's — the very end of the list.
add_executable(test_betainv_smoke test_betainv_smoke.cpp)
corvus_test_target(test_betainv_smoke)
add_test(NAME betainv COMMAND test_betainv_smoke)

add_executable(test_betainv_ulp test_betainv_ulp.cpp)
corvus_test_target(test_betainv_ulp)
# Links the public API, but re-derives the kernel's internal frame and its
# regime thresholds from src/betainv_data.h so the two cannot drift apart —
# hence the source root.
target_include_directories(test_betainv_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME betainv_ulp
  COMMAND test_betainv_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/betainv_p_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/betainv_q_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/betainv_backward_reference.txt)

add_executable(bench_betainv bench_betainv.cpp)
corvus_test_target(bench_betainv)
# Builds its point sets from the kernel's own regime constants in
# src/betainv_data.h and src/beta_data.h so the two cannot drift apart —
# hence the source root.
target_include_directories(bench_betainv PRIVATE ${PROJECT_SOURCE_DIR})
# Deliberately not registered with ctest: run manually on a quiet machine.

# bessel (i0/i1/i0e/i1e) consumes only the dd cores and exp_dd (both
# registered above; no log_dd, no lgamma/gamma/beta cores) — new family,
# appended at the end per house convention (trigamma's own comment).
add_executable(test_bessel_smoke test_bessel_smoke.cpp)
corvus_test_target(test_bessel_smoke)
add_test(NAME bessel COMMAND test_bessel_smoke)

add_executable(test_bessel_ulp test_bessel_ulp.cpp)
corvus_test_target(test_bessel_ulp)
# Re-derives the kernel's own split constant from src/bessel_data.h so the
# test and the kernel cannot drift apart — hence the source root.
target_include_directories(test_bessel_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME bessel_ulp
  COMMAND test_bessel_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/i0_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/i1_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/i0e_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/i1e_reference.txt)

add_executable(bench_bessel bench_bessel.cpp)
corvus_test_target(bench_bessel)
# Builds its point sets from the kernel's own split constant in
# src/bessel_data.h so the two cannot drift apart — hence the source root.
target_include_directories(bench_bessel PRIVATE ${PROJECT_SOURCE_DIR})
# Deliberately not registered with ctest: run manually on a quiet machine.

# lbeta lives in the beta TU (third export; PA's own lgamma-difference
# machinery re-handed) — in dependency position after beta.
add_executable(test_lbeta_smoke test_lbeta_smoke.cpp)
corvus_test_target(test_lbeta_smoke)
add_test(NAME lbeta COMMAND test_lbeta_smoke)

add_executable(test_lbeta_ulp test_lbeta_ulp.cpp)
corvus_test_target(test_lbeta_ulp)
add_test(NAME lbeta_ulp
  COMMAND test_lbeta_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/lbeta_reference.txt)

add_executable(bench_lbeta bench_lbeta.cpp)
corvus_test_target(bench_lbeta)
# Deliberately not registered with ctest: run manually on a quiet machine.

# trig (cos + sin, one TU): a NEW leaf family -- consumes only the dd
# primitives and its own tables (trig_data.h small region, trig_ph_data
# Payne-Hanek windows), no other family's cores -- so it registers last.
# The ULP gate needs the source root for src/trig_data.h (kTrigDMax is the
# kernel's own region boundary, so gate and kernel cannot drift apart).
add_executable(test_trig_smoke test_trig_smoke.cpp)
corvus_test_target(test_trig_smoke)
add_test(NAME trig COMMAND test_trig_smoke)

add_executable(test_trig_ulp test_trig_ulp.cpp)
corvus_test_target(test_trig_ulp)
target_include_directories(test_trig_ulp PRIVATE ${PROJECT_SOURCE_DIR})
add_test(NAME trig_ulp
  COMMAND test_trig_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/cos_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/sin_reference.txt)

add_executable(bench_trig bench_trig.cpp)
corvus_test_target(bench_trig)
# Deliberately not registered with ctest: run manually on a quiet machine.

# exp/expm1 and log/log1p/log1pmx (#32, #45): leaf assemblies over the exp_dd/log_dd cores
# gated at the top of this file -- a core regression fails under exp_dd/
# log_dd's own name first, then these certify the public assembly (final
# rounding, ScaleTwo saturation, specials blends).
add_executable(test_exp_smoke test_exp_smoke.cpp)
corvus_test_target(test_exp_smoke)
add_test(NAME exp COMMAND test_exp_smoke)

add_executable(test_exp_ulp test_exp_ulp.cpp)
corvus_test_target(test_exp_ulp)
add_test(NAME exp_ulp
  COMMAND test_exp_ulp ${CMAKE_CURRENT_SOURCE_DIR}/data/exp_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/expm1_reference.txt)

add_executable(bench_exp bench_exp.cpp)
corvus_test_target(bench_exp)
# Deliberately not registered with ctest: run manually on a quiet machine.

add_executable(test_log_smoke test_log_smoke.cpp)
corvus_test_target(test_log_smoke)
add_test(NAME log COMMAND test_log_smoke)

add_executable(test_log_ulp test_log_ulp.cpp)
corvus_test_target(test_log_ulp)
add_test(NAME log_ulp
  COMMAND test_log_ulp
  ${CMAKE_CURRENT_SOURCE_DIR}/data/log_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/log1p_reference.txt
  ${CMAKE_CURRENT_SOURCE_DIR}/data/log1pmx_reference.txt)

add_executable(bench_log bench_log.cpp)
corvus_test_target(bench_log)
# Deliberately not registered with ctest: run manually on a quiet machine.

# Guard harness (#53): scalar = span, sign/range, beta symmetry and the
# inverse bracket over seeded grids. It consumes every incomplete gamma/beta
# export, so it registers last; no reference file.
add_executable(test_guards test_guards.cpp)
corvus_test_target(test_guards)
add_test(NAME guards COMMAND test_guards)

# The length-1 fast path in the span drivers (v1.2.1, #110): every public
# span function gives the same bits for a value alone and inside a long span.
add_executable(test_span1 test_span1.cpp)
corvus_test_target(test_span1)
add_test(NAME span1 COMMAND test_span1)

# IEEE edges by exact bits on every path (span of one, each lane and tail
# position, in place, long span) and no access outside a span (#129, from the
# 2026-12 placement audit). Every public span function.
add_executable(test_edge_paths test_edge_paths.cpp)
corvus_test_target(test_edge_paths)
add_test(NAME edge_paths COMMAND test_edge_paths)

# Run-time target limit (#128): limit_target() moves active_target() and the
# kernels, a refused name changes nothing, clear_target_limit() restores, and
# threads that start right after it stay on the limited target.
find_package(Threads REQUIRED)
add_executable(test_target_limit test_target_limit.cpp)
corvus_test_target(test_target_limit)
target_link_libraries(test_target_limit PRIVATE Threads::Threads)
add_test(NAME target_limit COMMAND test_target_limit)

# FTZ/DAZ (#137): every entry point returns the same bits with the flush
# bits on, and hands them back. Includes src/fp_env.h, hence the kernel-test
# target; exits 77 where that header has no register access.
add_executable(test_fp_env test_fp_env.cpp)
corvus_kernel_test_target(test_fp_env)
add_test(NAME fp_env COMMAND test_fp_env)
set_tests_properties(fp_env PROPERTIES SKIP_RETURN_CODE 77)

add_executable(bench_span1 bench_span1.cpp)
corvus_test_target(bench_span1)
# Deliberately not registered with ctest: run manually on a quiet machine.

# A band must not slow down when the image's pages are unmapped (v1.2.1; the
# merge-masked constant loads in ErfcinvVec). Runs on Windows, passes
# without running elsewhere.
add_executable(test_masked_const test_masked_const.cpp)
corvus_test_target(test_masked_const)
add_test(NAME masked_const COMMAND test_masked_const)

# Survey of every span function, trimmed against mapped (v1.2.1). Manual.
add_executable(bench_cold bench_cold.cpp)
corvus_test_target(bench_cold)
