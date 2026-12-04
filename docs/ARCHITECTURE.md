# corvus — Internal Layering

How a call travels from the public API down to SIMD instructions, and where
the Highway dependency is contained. Detail on hazards, doctrine, and the
build lives in the other docs; this page is the map.

![corvus internal layering](architecture-layers.svg)

Adjacency is the relationship: each band rests on the one below it. Function
kernels and dd primitives share a band because both are written directly
against `ops::`; the dd primitives are not a layer beneath the kernels.

## The layers

**Public API** (`include/corvus/corvus.h`) — the installed surface. Functions
take and return `std::span`; the incomplete gamma/beta family also has
`double f(double...)` scalar entry points. The header includes only the
standard library and carries Doxygen.
No Highway type, macro, or header leaks through it.

**Dispatch** (`src/<fn>.cpp`) — one translation unit per function family; the
TU boundary is the sharing/dependency boundary (families consuming the same
cores share a TU with multiple `HWY_EXPORT`s). Each TU uses the Highway
`foreach_target.h` idiom to compile its kernels once per SIMD target, then an
`HWY_ONCE` section exports them and defines the public wrapper, which selects
the best target at runtime via `HWY_DYNAMIC_DISPATCH`. Each exported
Impl is a one-line forwarder into the shared driver (`src/driver-inl.h`):
`DriveUnary/Binary/Ternary` own the single loop shape — full-vector body plus
a tail that runs the same kernel (no scalar libm fallback) — and the
debug-only span-length assert. The tail is assembled in registers, with no
masked load or store, and a span of one element is broadcast, so a short
call does not wait on the caller's stores (v1.2.1). The tail pads its dead
lanes with its last element rather than zero, so they share a live lane's
region instead of dragging the specials scrub's safe point (and its region
core) into every short call (#42). The dispatched Impls take pointers and
one length, not `std::span` by value. `DriveScalarBinary/Ternary` are the scalar
entry points of the incomplete gamma/beta family: one point broadcast to
every lane, no loop, bit-identical to the span form. `active_target()`
lives in its own tiny TU (`src/target.cpp`); `src/route_census.cpp`
records which kernel routes a test input takes and is compiled only with
`CORVUS_ROUTE_CENSUS`.

**Kernels** (`src/<fn>-inl.h`, `src/<fn>_core-inl.h`) — the per-target
numerical code: region cores plus per-lane kernel drivers, invoked by the
shared driver, which is per-target code too and so sits in this band in the
diagram. Coefficient and breakpoint tables are generated offline, checked in
as `<fn>_data.*`, and never derived at runtime. Kernels never allocate. Every kernel documents its
approximation source and error bound at the definition site.

**Double-double primitives** (`src/dd-inl.h`, `src/dd_special-inl.h`,
`src/exp_dd-inl.h`, `src/log_dd-inl.h`) — compensated arithmetic for
intermediates that need more than working precision: classical
Dekker/Knuth/Kahan exact-sum and exact-product algorithms (`dd-inl.h`),
shared dd special functions (`dd_special-inl.h`), and corvus-owned
transcendental cores kept in mantissa+exponent form so power-of-two scaling
rounds last. These sit beside the kernels, not below the facade: they are
written against `ops::` like every other kernel, so they ride along in the
backend swap for free.

**SIMD facade** (`src/ops-inl.h`) — a deliberately small op surface
(load/store, arithmetic, FMA, compares, masks, a few specials, and
`TargetName`) whose names mirror `hn::` 1:1 and which carries only the ops
kernels actually use (unconsumed ops are removed, not kept speculatively).
It is the only file in the project allowed to touch `hn::`, which makes
it the single swap point: migrating to `std::simd` means reimplementing
this one file, nothing else, with kernels and dd primitives untouched.
Kernels reach it through `ops::`, aliased `op::` inside every kernel
header; since #8 even `active_target()` reaches the backend through
`ops::TargetName()`.

**Backend** (Google Highway) — provides per-target code generation and
runtime CPU dispatch across SSE2 through AVX-512 and NEON. Pulled in via
`find_package` or pinned FetchContent; the pin moves only with a
revalidation pass.

## Boundary rules (enforced, not aspirational)

- `hn::` appears in `ops-inl.h` and nowhere else.
- Highway headers, types, and macros never appear under `include/corvus/`.
- Fusion is requested in source (`ops::MulAdd`); FP contraction is off
  project-wide, so the facade is also the FMA policy boundary.
- Fast-math stays off in corvus's translation units: `CORVUS_FP_FLAGS`
  turns it off after any parent flags, and `src/fp_guard.h` fails the
  build if something turns it back on (#78).
- Exact dd residuals go through capability-guarded facade ops
  (`ops::ProdLow`), because Highway emulates `MulSub` on non-FMA targets in
  a way that would silently zero the residual.
