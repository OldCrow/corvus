# corvus — Performance

These timings come from five machines, with Release builds and one thread. They
are not contracts: corvus promises only the accuracy bounds in
[ACCURACY.md](ACCURACY.md).

## In short

- **Pass arrays.** A single call costs 1.4 to 11 times as much per value as a
  batch.
- **Always name the libm.** The same `lgamma` kernel is 5 times faster than the
  Windows C runtime's, and slower than Apple's on most ranges.
- `cos` and `sin` beat every system libm measured, by 2.8 to 8.5 times. `erf` and
  the core of `erfc` also beat every one.
- `log`, `log1p`, `expm1` and `erfc`'s tail lose to most libms. corvus rounds
  `log`, `log1p` and `expm1` correctly on every reference row and pays for it.
- **The incomplete beta inverses are the expensive functions.** They cost 0.4 to
  55 µs per value.

## Machines

| | Zen 4 | Coffee Lake | Kaby Lake | Ivy Bridge | M1 |
|---|---|---|---|---|---|
| CPU | Ryzen 7 7445HS | i9-9880H | i7-7820HQ | i7-3820QM | Apple M1 |
| tier, vector width | `AVX3_ZEN4`, 8 | `AVX2`, 4 | `AVX2`, 4 | `SSE4`, 2, no FMA | `NEON`, 2 |
| OS and libm | Windows 11, UCRT | macOS 26, Apple | macOS 13, Apple | Linux, glibc 2.39 | macOS 27, Apple |
| compiler | clang-cl | AppleClang 21 | AppleClang 15 | clang 18 | AppleClang 21 |
| corvus version | v1.2.0 | v1.3.0 | v1.2.0 | v1.2.0 | v1.2.0 |
| evidence folder | `2026-11-01-zen4-v1.2.0` | `2026-12-23-coffeelake-v1.3.0` | `2026-11-01-kaby-v1.2.0` | `2026-11-11-ivybridge-v1.2.0` | `2026-11-01-m1-v1.2.0` |

Unless a table says otherwise, each figure is the median of repeated timings on
seeded inputs, from the second of at least two full passes on a quiet machine.
The two passes agree within about 5% on most rows; "What moves a number" covers
the rest.

The v1.2.0 figures date from November 2026. No kernel's arithmetic has changed
since:

- v1.2.1 made short calls cheaper, and removed a slowdown of `erfcinv` and
  `log1p` on Windows.
- v1.3.0 adds a few ns to each call.
- Coffee Lake and Kaby Lake timed v1.2.1 and v1.3.0 side by side in full, and
  most medians agree within 2%.

Paths under `docs/bench-evidence/` are in the repository, not in release
tarballs. `docs/bench-evidence/PERFORMANCE-LEDGER-v1.2.0.md` holds the full
v1.2.0 record, with every pass and before-and-after table.

## Against the system libm

One million values, array to array. The ratio is libm time over corvus time, so
above 1 corvus is faster. corvus's ns per element is in brackets. Compare ratios
down a column only, because each column has a different libm.

| function | range | Zen 4, UCRT | Coffee Lake, Apple x86 | Kaby Lake, Apple x86 | Ivy Bridge, glibc | M1, Apple arm64 |
|---|---|---:|---:|---:|---:|---:|
| `cos` | | 8.44× (1.06) | 6.76× (2.56) | 7.20× (3.05) | 2.81× (8.46) | 5.21× (2.50) |
| `sin` | | 8.52× (1.06) | 6.64× (2.52) | 6.68× (3.26) | 2.79× (8.51) | 5.02× (2.61) |
| `exp` | | 1.85× (1.36) | 0.69× (6.27) | 0.70× (8.32) | 1.69× (7.01) | 2.59× (2.27) |
| `expm1` | | 1.07× (3.07) | 0.94× (8.34) | 0.97× (11.07) | 0.44× (24.75) | 0.45× (6.78) |
| `log` | | 1.50× (2.12) | 0.47× (8.01) | 0.44× (10.28) | 0.56× (13.86) | 0.66× (4.11) |
| `log1p` | | 0.91× (4.93) | 0.41× (15.21) | 0.39× (18.81) | 0.43× (33.92) | 0.32× (13.76) |
| `log1pmx` † | | 0.50× (11.36) | 0.28× (27.39) | 0.26× (33.66) | 0.19× (56.67) | 0.23× (27.11) |
| `erf` | | 6.28× (1.67) | 3.77× (5.50) | 3.64× (6.69) | 3.61× (7.54) | 6.52× (1.99) |
| `erfc` | [−6, 6], core | 7.47× (2.41) | 3.08× (6.48) | 3.21× (7.78) | 2.49× (11.11) | 3.28× (3.91) |
| `erfc` | [6, 28], tail | 2.04× (9.74) | 0.90× (23.32) | 0.85× (29.95) | 0.48× (79.25) | 0.38× (26.68) |
| `erfc` | [−6.5, 28], mixed | 1.54× (12.68) | 0.62× (33.00) | 0.64× (41.00) | 0.39× (87.74) | 0.42× (27.80) |
| `lgamma` | [0.5, 2.5], zeros | 5.06× (5.67) | 0.92× (13.69) | 0.91× (16.55) | 0.32× (58.82) | 0.47× (25.11) |
| `lgamma` | [2.5, 8], table | 7.07× (5.33) | 0.39× (22.84) | 0.44× (27.20) | 1.46× (17.97) | 1.39× (6.31) |
| `lgamma` | [8, 1000], Stirling | 1.92× (6.93) | 0.83× (20.14) | 0.83× (24.74) | 0.41× (47.09) | 0.40× (21.84) |
| `lgamma` | [0.01, 100], mixed | 5.03× (11.07) | 0.59× (28.23) | 0.59× (34.02) | 0.38× (53.10) | 0.40× (23.32) |
| `lgamma` | [−30, −0.01] | 1.97× (24.54) | 0.58× (64.59) | 0.59× (79.49) | 0.92× (138.70) | 0.59× (54.15) |

† Against `log1p(x) - x`, which cancels near 0: a cost reference, not an
equivalent function.

Array size matters to the libm more than to corvus. From 1,000 to 1,000,000
values on Zen 4, `erf` costs corvus 1.67 to 1.70 ns and the UCRT 6.2 to 10.5, so
the ratio runs from 3.65× to 6.28×. Not all of that is cache: the two largest
sizes also differ from the smaller ones in buffer alignment.

## Cost per element, by region

The other functions have no system libm to compare with. Figures are ns per
element, array to array, with thousands of values per call.
[ACCURACY.md](ACCURACY.md) describes the regions (R1 to R4 and the named ones).

| ns per element | Zen 4 | Coffee Lake | Kaby Lake | Ivy Bridge | M1 |
|---|---:|---:|---:|---:|---:|
| `digamma` (0, 1) | 8.8 | 21 | 24 | 89 | 31 |
| `digamma` [1, 2) | 8.8 | 21 | 26 | 71 | 29 |
| `digamma` [2, 8) | 13.7 | 32 | 37 | 102 | 41 |
| `digamma` x ≥ 8 | 7.0 | 17.3 | 20 | 48 | 19.8 |
| `digamma` x < 0 | 27 | 58 | 68 | 168 | 65 |
| `trigamma` (0, 1) | 10.4 | 25 | 29 | 109 | 38 |
| `trigamma` [1, 2) | 10.4 | 25 | 31 | 84 | 36 |
| `trigamma` [2, 8) | 16.2 | 39 | 48 | 138 | 52 |
| `trigamma` x ≥ 8 | 5.6 | 13.9 | 16.7 | 45 | 14.6 |
| `trigamma` x < 0 | 27 | 57 | 79 | 163 | 57 |
| `i0` / `i1`, 0 < x ≤ 8 | 13.9 | 35 | 41 | 166 | 64 |
| `i0` / `i1`, 8 < x ≤ 700 | 6.2 | 18.5 | 21 | 75 | 18.6 |
| `i0` / `i1`, both regions, mixed sign | 19.2 | 45 | 53 | 146 | 61 |
| `erfinv` [−0.5, 0.5] | 3.4 | 8.7 | 10.5 | 37 | 11.6 |
| `erfinv` [−0.999, 0.999] | 15.6 | 39 | 47 | 82 | 38 |
| `erfcinv` [0.5, 1.5] | 3.5 ‡ | 8.5 | 10.9 | 39 | 12.4 |
| `erfcinv` [1e−6, 0.5] | 14.2 ‡ | 30 | 37 | 78 | 38 |
| `erfcinv` subnormal input | 31.6 ‡ | 56 | 70 | 144 | 61 |
| `gamma_p` R1 series, a in [2, 19] | 98 | 229 | 281 | 776 | 272 |
| `gamma_q` R2 fraction, a in [2, 19] | 58 | 146 | 185 | 361 | 204 |
| `gamma_p` R3 ridge, a in [50, 10⁶] | 54 | 127 | 153 | 458 | 188 |
| `gamma_q` R4, a in [0.05, 1.5] | 76 | 170 | 201 | 620 | 216 |
| `beta_p` R1 series | 273 | 642 | 777 | 2,167 | 836 |
| `beta_q` R2 fraction | 285 | 658 | 827 | 2,282 | 868 |
| `beta_q` R2, one shape ≥ 2⁴⁷ | 450 | 1,072 | 1,264 | 3,374 | 1,353 |
| `beta_p` R3 ridge | 476 | 1,059 | 1,287 | 4,162 | 1,430 |
| `beta_q` R4, one tiny shape | 269 | 639 | 740 | 2,212 | 856 |
| `beta_p` R4, result near 1 | 528 | 1,314 | 1,547 | 4,928 | 1,826 |
| `lbeta`, main band | 112 | 266 | 321 | 683 | 308 |
| `lbeta`, both shapes huge | 75 | 187 | 241 | 526 | 222 |
| `gamma_p_inv` / `gamma_q_inv`, deep-small | 47 / 1,104 | 117 / 2,161 | 156 / 2,812 | 316 / 5,904 | 150 / 2,996 |
| … a < 20, near the median | 911 / 1,541 | 1,943 / 2,836 | 2,515 / 3,652 | 6,587 / 7,714 | 2,927 / 3,750 |
| … a < 20, deep tail | 636 / 918 | 1,370 / 1,864 | 1,794 / 2,451 | 3,358 / 5,050 | 1,701 / 2,970 |
| … a ≥ 20, ridge | 868 / 871 | 1,930 / 1,949 | 2,603 / 2,581 | 5,876 / 5,882 | 3,138 / 3,144 |
| … a ≥ 20, deep tail | 1,424 / 1,084 | 3,109 / 2,303 | 4,072 / 3,047 | 9,091 / 6,495 | 4,090 / 3,559 |
| `beta_p_inv` / `beta_q_inv`, deep-small | 378 / 2,799 | 903 / 4,660 | 1,073 / 5,850 | 2,940 / 9,165 | 1,205 / 3,794 |
| … both shapes tiny | 660 / 662 | 1,517 / 1,516 | 1,828 / 1,815 | 4,712 / 4,703 | 1,878 / 1,877 |
| … moderate shapes | 1,577 / 2,708 | 3,610 / 5,779 | 4,528 / 7,387 | 11,140 / 18,865 | 5,130 / 7,587 |
| … ridge | 6,663 / 6,662 | 13,278 / 13,316 | 16,296 / 16,626 | 46,497 / 46,468 | 17,817 / 17,836 |
| … skewed shapes | 7,977 / 9,849 | 13,783 / 16,935 | 17,273 / 21,061 | 41,171 / 50,935 | 15,694 / 19,237 |
| … skewed, gamma-limit | 8,255 / 10,618 | 14,149 / 18,720 | 17,425 / 22,883 | 41,996 / 54,592 | 17,099 / 21,085 |

‡ Measured after v1.2.1. v1.2.0 read 15.1 and 23.8 on the first two rows, because
of the slowdown described under "Memory pages"; the subnormal row is still
v1.2.0's. The 14.2 is over [2⁻²⁶, 0.5].

- **Cost follows the region, not the function.** `beta_p_inv` spans a factor of
  more than 20 on Zen 4.
- **Mixed regions can cost more than either region alone.** Every value in a
  vector pays for each region that any of them needs. On Zen 4 `i0` costs 13.9
  and 6.2 ns on its two regions, and 19.2 when they are mixed. Sorting or
  grouping inputs by region helps.
- **Double-double arithmetic is the price of the accuracy.** It costs most
  without fused multiply-add. On Ivy Bridge the zeros of `lgamma` cost 3.6 times
  Kaby Lake's figure, where the vector width alone predicts 2. That ratio also
  includes Ivy Bridge's older core, and no test separates the two. In four
  libstats workloads on that machine one internal routine, `LgammaDiffDd`, took
  31 to 48% of the time.
- **Table lookups are slow on Coffee Lake and Kaby Lake.** Their gather
  instruction is weak: Ivy Bridge, with half the width and no gather, runs
  `lgamma`'s table region 1.5 times faster than Kaby Lake. A variant without
  gathers is planned.

## One value, and short arrays

These figures are for v1.3.0, the median of three processes on each machine.
Each cell gives ns per value in a batch of 4,096, then ns for a single call to
`double f(double)`.

| batch / single | Zen 4 | Coffee Lake | Kaby Lake | Ivy Bridge | M1 |
|---|---:|---:|---:|---:|---:|
| `erf` [−3, 3] | 1.7 / 15.9 | 5.4 / 25 | 6.4 / 30 | 7.6 / 18.7 | 2.0 / 6.3 |
| `exp` [−20, 20] | 1.3 / 13.8 | 6.0 / 27 | 7.3 / 33 | 7.6 / 17.8 | 2.3 / 6.4 |
| `lgamma` [1, 21] | 14.2 / 53 | 41 / 82 | 52 / 104 | 61 / 84 | 25 / 37 |
| `erfinv` [−0.5, 0.5] | 3.4 / 28 | 8.8 / 40 | 10.0 / 47 | 37 § / 79 | 11.6 § / 30 |
| `erfcinv` (0, 2) | 15.6 / 68 | 38 / 85 | 45 / 102 | 81 / 116 | 37 / 54 |

§ The program times this row first, and in this run it read slow: 55 on Ivy
Bridge and 15.5 on the M1. The figures shown come from a pinned run (Ivy Bridge)
and from the v1.2.0 pass (M1). "The first milliseconds of a process" explains the
Ivy Bridge reading.

The next table gives ns per call for a span of n values that the caller has just
written:

| | n | Zen 4 | Coffee Lake | Kaby Lake | Ivy Bridge | M1 |
|---|---:|---:|---:|---:|---:|---:|
| `erf` | 1 | 19.1 | 30 | 37 | 29 | 10.7 |
| | 2 | 23 | 33 | 42 | 32 | 13.3 |
| | 4 | 24 | 43 | 50 | 48 | 17.5 |
| | 7 | 27 | 60–73 | 77 | 77–89 | 29 |
| `erfcinv` (0, 2) | 1 | 70 | 92 | 113 | 130 | 61 |
| | 2 | 109 | 139 | 173 | 190 | 88 |
| | 4 | 135 | 176 | 214 | 351 | 165 |
| | 7 | 145 | 313–333 | 380 | 625 | 293 |

- **A single call costs one whole vector.** On Zen 4 seven `erf` values cost 27 ns
  in one call and about 110 one at a time.
- **Freshly written input costs extra.** A vector load cannot take its data
  straight from several smaller stores that are still in flight. On Kaby Lake
  `erfinv` pays about 30 ns more for four values written just before the call
  than for four written long before.
- **v1.2.1 halved the cost of single calls on Windows**, where each call had been
  waiting for the one before: `erfinv` went from 64.7 to 29.3 ns and `erf` from
  32.9 to 15.7. Elsewhere the gain was 0 to 16%.
- **v1.2.1 has one cost on Kaby Lake.** Two or three values left over after a full
  vector take 2 to 8 ns more than before, but a call with only 2 or 3 values
  takes 6 to 12 ns less.

### Flush-to-zero

Since v1.3.0 every call checks the flush-to-zero mode, and switches it off for
its own duration if it is on. Batches are unchanged on every machine. A
one-value call pays, in ns:

| | check, default mode | extra with the mode on | does `-ffast-math` turn it on? | do new threads inherit it? |
|---|---:|---:|---|---|
| Zen 4, Windows, clang-cl 23 | 0.5–2.5 | 2–12 | no | no |
| Coffee Lake, macOS 26, AppleClang 21 | 0.3–3.9 | 3–4 | no | no |
| Kaby Lake, macOS 13, AppleClang 15 | 0.7–4.7 | 2–7 | no | no |
| Ivy Bridge, Linux, clang 18 | 0.4–4.2 | 3–7 | yes, when linking | yes |
| M1, macOS 27, AppleClang 21 | up to 1.2 | 42–79 | no | no |

On the M1 a single `erf` or `exp` costs 6 to 8 times as much with the mode on.
The likely reason is that changing the mode stops one call from overlapping the
next.
[USER-GUIDE.md](USER-GUIDE.md) shows how to avoid that.

On Linux GCC 13 also turns the mode on when linking. A shared library linked with
`-ffast-math` turns it on for the whole program under clang 18, but not under
GCC 13.

## Batching gain

This table compares corvus with itself, never with another library: how much
faster a batch is than one call per element. Each range covers the family's
regions.

| batching gain | Zen 4 | Coffee Lake | Kaby Lake | Ivy Bridge | M1 |
|---|---:|---:|---:|---:|---:|
| `gamma_p` / `gamma_q` | 6.1–8.4× | 3.1–3.9× | 3.1–3.9× | 1.8–2.0× | 1.8–2.0× |
| `beta_p` / `beta_q` | 6.2–8.0× | 3.1–4.0× | 3.2–4.0× | 1.7–2.0× | 1.7–2.0× |
| `digamma` | 6.1–12.6× | 2.9–4.4× | 2.9–4.8× | 1.6–2.1× | 1.7–2.1× |
| `trigamma` | 5.5–13.2× | 2.8–4.7× | 2.6–6.5× | 1.6–2.2× | 1.6–2.1× |
| `i0` / `i1` / `i0e` / `i1e` | 6.3–12.1× | 2.8–4.7× | 2.9–4.5× | 1.5–2.2× | 1.5–2.2× |
| `lbeta` | 6.0–8.4× | 3.1–4.0× | 3.2–4.0× | 1.8–2.0× | 1.7–2.0× |
| `erfinv` / `erfcinv` | 6.0–17.9× | 2.3–4.8× | 2.2–5.1× | 1.5–2.3× | 1.5–2.4× |
| `gamma_p_inv` / `gamma_q_inv` | 3.8–8.0× | 2.3–4.0× | 2.3–4.0× | 1.2–2.0× | 1.4–2.0× |
| `beta_p_inv` / `beta_q_inv` | 3.1–7.8× | 2.0–3.8× | 2.1–3.9× | 1.2–2.2× | 1.3–2.0× |

The gain tracks the vector width. Three points qualify the figures:

- All columns but Coffee Lake's predate v1.2.1, which made single calls cheaper,
  so today's gains are somewhat smaller.
- Zen 4's 17.9× is `erfinv` [−0.5, 0.5], which the v1.3.0 figures above put at 8×.
- Kaby Lake's 6.5× rests on one unsteady baseline reading. Its next highest
  `trigamma` region reads 4.9×.

## CPU, compiler and version

- **CPU.** The same binaries run on Coffee Lake in 0.79 to 0.85 of Kaby Lake's
  time, except for `erf`, where the position of the stack decides (see "Where
  constants and the stack land").
- **AppleClang.** On Coffee Lake, builds from AppleClang 21 and 15 read the same,
  again except for `erf`.
- **GCC.** One GCC 13 pass on Ivy Bridge was slower than clang 18 on almost every
  row, by 2 to 8% on most and 15 to 18% on a few; `expm1` was 11% faster.
- **v1.2.0.** The table shows time before v1.2.0's kernel changes over time after
  them. The changes also cost 1 to 3% on `lgamma`'s zeros and `lbeta`'s main band,
  for a reason not yet traced.

| | Zen 4 | Kaby Lake | M1 |
|---|---:|---:|---:|
| `lgamma` [2.5, 8], table | 2.44× | 1.61× | 6.92× |
| `lgamma` negative axis | 1.37× | 1.32× | 1.43× |
| `beta_p` R1 series | 1.32× | 1.31× | 1.33× |
| `beta_q` R2 fraction | 1.85× | 1.86× | 1.91× |
| `beta_q` R2, one shape ≥ 2⁴⁷ | 1.52× | 1.57× | 1.58× |

## Not measured

- **Several threads.** corvus starts no threads, takes no locks and allocates
  nothing, so callers can split arrays freely. How that scales has not been
  timed.
- **AVX-512 beyond Zen 4.** None of the machines is an Intel CPU with AVX-512;
  `AVX3_SPR` and `AVX10_2` have run only under an emulator.
- **MSVC builds**, which stop at AVX2 by default.
- **Other special-function libraries**, SciPy included. No speed ratio against
  one is supported.
- **Lower tiers on newer CPUs.** Builds capped to a lower tier are tested for
  accuracy, but their speed has not been tabulated.
- **Power**, and the effect of code size on a real program's instruction cache.

## What moves a number

Repeated runs on a quiet machine can still differ. These effects are known to
cause it; the sections below explain most of them.

| Effect | Machines | Size | Cause |
|---|---|---|---|
| First milliseconds of a process | Zen 4, Ivy Bridge | 1.4–1.5× on the first rows | the core's speed at start; on Zen 4 the mechanism is unproven |
| Position of constants and stack | Coffee Lake, Kaby Lake | up to 1.4× on functions that use tables | a delayed load after a gather |
| Untouched memory pages | Zen 4, Windows | 3–4× on `erfcinv` and `log1p` | a constant on a page nothing else had read; fixed in v1.2.1 |
| Buffer alignment | Zen 4 at least | not measured | arrays that straddle cache lines |
| Steps between processes, short arrays | Ivy Bridge | up to 1.3× on `erf` and `exp` | unknown |
| Steps between processes | M1 | 1.07–1.30× on seven rows; about 1.35× on `erfinv` | unknown |

### The first milliseconds of a process

**Zen 4.** A process sometimes runs its first few milliseconds of timed work about
1.5 times slower than the rest. Six processes of the v1.2.0 benches narrow the
cause:

- **Only the start of a program is hit.** Every slow reading is among its
  program's first three rows: `digamma` and `trigamma` on (0, 1), `i0` on (0, 8],
  and the first rows of `bench_exp` and `bench_trig`. In three other Zen 4 sets
  only two later readings are slow, out of several hundred: one of corvus's at
  1.33 and one of the C runtime's at 1.57, each alone.
- **It is not corvus.** In `bench_exp` the C runtime's own `exp` slowed by 1.4
  along with corvus's, and both recovered within about 2 ms of timed work.
- **Its size does not depend on the kernel.** It is 1.49 to 1.50 on `digamma`,
  `trigamma`, `i0`, `exp` and `cos`, where a memory-placement effect should vary.

That points to the core, not the code. Three candidates fit, and none has been
separated from the others:

- The clock may still be rising from idle.
- The thread may start on one of the CPU's slower cores. Two of its six run 1.4 to
  1.5 times faster than the other four, by a libstats measurement, and the
  benches do not pin their thread.
- Windows may throttle the process to save power, which slows a process about 1.5
  times when the screen is locked.

**Ivy Bridge.** The same symptom is explained here. Under Linux's `schedutil`
governor the first band read 1.4 to 1.5 times slow until the benchmark was pinned
and warmed for 2 s. Since then it has read true but for one process, about 8%
high.

**Kaby Lake** reads its first cells 5 to 12% high.

A long-running program meets this once, if at all. A benchmark should pin its
thread and run for 2 s before it times anything.

### Where constants and the stack land

This effect is proven on Coffee Lake and Kaby Lake: moving the data turns it on
and off. On these CPUs a load is delayed if it follows an AVX2 gather and touches
bytes 0x7c0 to 0x7cf of its 4 KB page. A short program without corvus shows it.
Two things put corvus's loads there:

- **The linker** places each kernel's constants. On Kaby Lake `erf` with a fixed
  input costs 33.6 ns, or 44 to 47 at 3 of the 64 positions its constants can
  take.
- **The stack** holds constants the compiler has spilled, and its position
  depends on the size of the environment variables. On Coffee Lake one unchanged
  binary reads 5.4 or 7.7 ns per `erf` element. The 12 to 15 ns steps at n = 3 and
  n = 7 there follow the stack's position too.

Two builds, or two shells, can therefore differ by up to 40% on a kernel that
uses a table. Which Kaby Lake figures here were affected is not known. Ivy Bridge
and the M1 have no gather instruction, and Zen 4 has not been probed.

### Memory pages

This effect was demonstrated on Zen 4 under Windows and fixed in v1.2.1. If the
link left one of their constants on a page nothing else had read, `erfcinv` ran 4
times slower, and `log1p` 3.2 times, for the life of the process. v1.2.0's own
benches were such a process for `erfcinv`, judging by the same fourfold gap.

A sweep of 41 ranges finds no other case. But each program links differently, and
about 1,850 loads of the same kind remain in each AVX-512 target. No other OS has
been tested.

### Buffer alignment

The benches take whatever address the allocator gives. On Zen 4 arrays of 100,000
values and more started 32 bytes into a 64-byte cache line, so every load and
store crossed a line. Smaller arrays were aligned in some processes and not in
others. Any comparison of array sizes therefore mixes cache size with alignment.

### Steps between processes on the M1

Seven bands step by 1.07 to 1.30 times from one process to the next. Each holds
one of two or three exact values, in later rows as well as the first. `i0` on
(0, 8] reads 59.2 or 64.2 ns, never between; the cost table shows the 64.2.
`erfinv` on [−0.5, 0.5] has since read 11.5 in some runs and 15.5 in others.

## Reproducing this

On Windows:

```powershell
tools\quiet_bench.ps1 -Targets bench_lgamma -ExpectTarget AVX3_ZEN4
```

On macOS and Linux:

```sh
tools/quiet_bench.sh -b build -t AVX2 bench_lgamma
```

Both scripts wait until the rest of the machine uses under 5% of the CPU for two
consecutive 10-second windows, and record the load before each program.

- Use a Release build, and link only the library: a test that compiles a kernel
  header itself measures different code.
- Check the tier each bench prints. Compare two builds from two separate trees.
- Run at least two processes, and more if a first row looks slow.
- **Coffee Lake and Kaby Lake**: also vary the size of the environment
  (`tools/audit/stack_sweep.py`).
- **Linux desktops**: quit Electron applications. Locking the screen is not
  enough, because they keep rendering behind it.
- **Apple Silicon**: gate at 10%, not 5%, and publish a figure only if two runs
  agree. macOS services keep an efficiency core busy, which reads as about 12%
  load while the bench has a performance core to itself.

`docs/bench-evidence/perf_tables.py` prints the cost-per-region and batching-gain
tables.

## Open work

| Issue | Question |
|---|---|
| #22 | A `lgamma` table lookup without gathers, for Coffee Lake and Kaby Lake |
| #96 | The 1 to 3% that v1.2.0 added to `lgamma`'s zeros and `lbeta` |
| #97 | Which mechanism slows the first milliseconds on Zen 4; the M1's steps |
| #111 | Cost of the internal routine that dominates four libstats workloads |
| #120 | Which figures here the constant and stack position affected; a remedy |
| #121 | Freshly written input, and the remainder after a full vector on AVX2 |
| #133 | Buffer alignment, pinning and warm-up in the benches |
| #134 | The remaining loads that an untouched page could slow |
