# Audit probes

Probes from the placement, SIMD and threading audit
(its open part is `docs/bench-evidence/PLACEMENT-PROBES.md`), kept so other fleet machines
can repeat #132's checks against Z's results. They are not tests: nothing
here gates, and CI does not build them.

| File | What it does |
|---|---|
| `gen_edges.py` | Writes the IEEE edge-case inputs (87,927 rows) from the repo's hunt families. Deterministic: the same repo gives the same file on every machine. |
| `edge_probe.cpp` | Evaluates every row as a span of one on each tier and holds every other path to those bits: each lane of full vectors and tails, span lengths 1–17, 33 and 1001, shuffled order, in place, and the scalar entry point. Writes `tier, line, bits`. |
| `hash_edges.py` | Hashes the results per tier and function, and compares them with a reference. |
| `z_edge_hashes.txt` | Z's hashes (Zen 4, clang-cl 23.1.7, all 7 x86 tiers, default FP mode, 0 path mismatches), at the commit that added this folder. |
| `conc_probe.cpp`, `fns.h` | Concurrent first calls: resets Highway's chosen target, releases all threads at once, each thread's first call through a different function. Every result must equal the single-threaded bits. |
| `fleet_check.sh` | Everything that needs no quiet machine, in one run: builds, gates, ULP reports against v1.2.1, edge rows, run-time limits, on every tier named. |
| `ulp_compare.sh` | The 18 ULP-report gates on two build trees, compared. `fleet_check.sh` calls it. |
| `ftz_probe.cpp`, `ftz_startup.sh` | Which builds start with flush-to-zero on, whether threads inherit it, and what one switch costs. No corvus code. |
| `guard_bench.sh`, `guard_medians.py` | #137's guard timing: before, after, after with FTZ on. Needs a quiet machine. |
| `stack_sweep.py` | #120 through the stack: runs an unchanged `bench_erf` at 128 stack positions and predicts the slow ones from its machine code. macOS on an Intel CPU with AVX2 (K, C). Needs a quiet machine. |
| `gather_probe.cpp` | #120 without corvus: scans a whole page for offsets where a load just after a gather is slow, 256-bit and 512-bit. For Z and any other new CPU. |

## Gather probe (#120), Z

Optional, and v1.4.0's. From the repo root in a vcvars64 prompt, on AC power,
otherwise idle; well under 2 minutes:

```bat
clang-cl /O2 /EHsc /std:c++20 tools\audit\gather_probe.cpp
gather_probe.exe > gather_probe.txt
```

Every row should name the CPU's own window or say `none`. Coffee Lake
gives 0x7b9-0x7cf on all ten 256-bit gather rows and `none` on `load256`.
Offsets that differ from row to row, or appear on a `load` row, are noise: run
it again. `none` means that no delay reached past the end of the gather. Delete
the `.exe` and `.obj` afterwards.

## Stack sweep (#120), K

Optional, and v1.4.0's: nothing in v1.3.0 waits for it. About 2 minutes a
program after two quiet samples. Use the packaged binaries, unpacked, so that
the result compares with C's (`docs/bench-evidence/2026-12-23-coffeelake-v1.3.0/`):

```sh
python3 tools/audit/stack_sweep.py -o build-stack <unpacked>/v1.3.0/tests/bench_erf <unpacked>/v1.2.1/tests/bench_erf
```

`summary.txt` draws the predicted and the measured slow positions, one above
the other. If they match, the stack effect is on K too. If K is slow nowhere,
that is a finding: keep the output.

## Build

From the repo root (Windows: clang-cl from a vcvars64 environment, AGENTS.md):

```sh
cmake -S tools/audit -B build-audit -DCMAKE_BUILD_TYPE=Release
cmake --build build-audit --target edge_probe conc_probe
python tools/audit/gen_edges.py . > edges.txt
```

`--limit=<tier>` runs one tier through the public `corvus::limit_target()`
(#128); its results should equal a build capped to that tier.

## Fleet runbook, v1.3.0: K and I (done 2026-12-22 and 23)

Run every command from the repo root. All output goes in `build-*` folders
there, which git ignores; delete them once the evidence is committed.

Do the steps in order. If a check fails or differs, keep the output, report
it, and do not work around it. Change no source.

**0. Setup.** AGENTS.md session start; `git fetch`, check out `dev/v1.3.0`,
pull. HEAD must contain this section and the tree must be clean.
`gen_edges.py` needs mpmath:

```sh
python3 -m venv build-mpv
build-mpv/bin/pip install mpmath
```

**1. Checks that need no quiet machine.** About 5 minutes a tier for the
edge rows on the M1; the builds come on top, and a 2012 laptop is slower.

K (AppleClang 15):

```sh
PYTHON=build-mpv/bin/python tools/audit/fleet_check.sh build-fleet AVX2 SSE4 SSSE3 SSE2
```

I, once per compiler, each with its own work folder:

```sh
CXX=clang++-18 PYTHON=build-mpv/bin/python tools/audit/fleet_check.sh build-fleet-clang SSE4 SSSE3 SSE2
```

```sh
CXX=g++-13 PYTHON=build-mpv/bin/python tools/audit/fleet_check.sh build-fleet-gcc SSE4 SSSE3 SSE2
```

Expect `ALL PASS`, and in `evidence/summary.txt`:
- Highway 1.4.0, and 0 compiler warnings. K's configure warns that
  AppleClang 15 is below the supported floor; that is expected.
- Every test passes on every tier: 44 of 44 up to `e520e35`, one or two more
  with #140's `hwy_headers_*` tests. `fp_env` run and not skipped.
- 18 gates, 0 differ, on every tier.
- 87,927 rows and 0 path mismatches per tier, and every function's hash
  equal to Z's for the same tier. A function that differs is a finding: keep
  `edge-<tier>.tsv` and send its rows to Z for a row-level diff.
- Every tier above the native one refused by `limit_target`.
- K only: SSE2 refused too, and its edge rows run in an SSE2-capped build.
  AppleClang's x86-64 baseline is SSSE3, so an uncapped build has no SSE2 tier.

I also compares its two compilers' reports; expect no output:

```sh
diff -r build-fleet-clang/evidence/ulp-reports build-fleet-gcc/evidence/ulp-reports
```

**2. I only: #132's GCC flags, contraction and TSan.** The list below, "I
(GCC)".

**3. Flush-to-zero: who turns it on, and what a switch costs.** K:

```sh
tools/audit/ftz_startup.sh clang++ | tee build-fleet/evidence/ftz_startup.txt
```

I:

```sh
tools/audit/ftz_startup.sh clang++-18 g++-13 | tee build-fleet-clang/evidence/ftz_startup.txt
```

There is no expected answer; the output is the result. It separates two
questions that a benchmark alone mixes:

| Question | Decided by | Read it from |
|---|---|---|
| Does a program start with FTZ on? | compiler, its link step, the OS | `startup: main=` for each build variant |
| Do new threads have it? | OS and C library | the two `new thread=` values |
| Does `fesetenv(FE_DFL_ENV)` clear it, and `fesetenv` restore it? | C library | the last state line |
| What does one switch cost? | the CPU: the instructions run in user mode | the cost table, `switch` less `no switch` |

K and M share an OS family and differ in CPU; K and I are both Intel and
differ in OS. So K against M shows the CPU's part, and K against I the
operating system's (with two different Intel cores, so compare the state
lines, not the costs).

**4. Guard timing (#137), quiet machine.** Build the tree from before the
guard, with today's bench:

```sh
W="$PWD/build-fleet"
mkdir -p "$W/before" && git archive 1bf1e73 | tar -x -C "$W/before"
/bin/cp -f tests/bench_span1.cpp "$W/before/tests/"
cmake -S "$W/before" -B "$W/before/build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DCORVUS_WERROR=ON
cmake --build "$W/before/build"
```

On I, set `W` to the clang folder and put `CXX=clang++-18` before the first
`cmake`. Then STOP and ask the user to quiet the machine, and ask before
suspending any process. K, with the processes its v1.2.1 leg suspended
(leave `SUSPEND` out if the user says no):

```sh
SUSPEND='mediaanalysisd corespotlightd spotlightknowledged mdworker_shared mdbulkimport storeuid CGPDFService VTEncoderXPCService VTDecoderXPCService photolibraryd photoanalysisd OneDrive contactsd AddressBookSourceSync cloudd bird suggestd ScreenSaverEngine' tools/audit/guard_bench.sh "$W/before/build" "$W/new-AVX2" AVX2 "$W/evidence/fp-env-guard"
```

I:

```sh
tools/audit/guard_bench.sh "$W/before/build" "$W/new-SSE4" SSE4 "$W/evidence/fp-env-guard"
```

Then, on both:

```sh
python3 tools/audit/guard_medians.py "$W/evidence/fp-env-guard" | tee "$W/evidence/fp-env-guard/medians.txt"
```

Nine runs of about 35 seconds once the machine is quiet. The script stops
after three failed gates in a row and names the busiest processes. Check
before you start that no video wallpaper or screen saver is running (it
cost M's first sitting).

**5. Evidence.** Copy `evidence/` to
`docs/bench-evidence/<date>-kaby-v1.3.0/` or `<date>-ivybridge-v1.3.0/` (I:
`clang/` and `gcc/` inside it) and add a README.md: setup, results per step,
deviations. For the timing, use the table of
`docs/bench-evidence/2026-12-21-m1-v1.3.0/fp-env-guard/README.md`. Record
the results in PLAN.md: the machine's row, #132, and the FTZ table under
"FTZ by machine". Leave ACCURACY.md, PERFORMANCE.md, USER-GUIDE.md and the
issues to the release docs pass. Ask the user before you commit and push:
both need their YubiKey.

## Z: the flush-to-zero probe (done 2026-12-23)

`ftz_startup.sh` is for macOS and Linux, so build the probe by
hand. Check out `dev/v1.3.0`, pull, and run this from the repo root in
`pwsh` 7, inside a vcvars64 environment:

```powershell
$W = Join-Path $env:TEMP "corvus-ftz"
New-Item -ItemType Directory -Force $W | Out-Null
$out = & {
  clang-cl --version | Select-Object -First 1
  $variants = [ordered]@{
    "plain" = @(); "/fp:fast" = @("/fp:fast")
    "-ffast-math" = @("/clang:-ffast-math"); "-Ofast" = @("/clang:-Ofast")
  }
  foreach ($v in $variants.Keys) {
    $exe = Join-Path $W "probe.exe"
    Remove-Item $exe -ErrorAction SilentlyContinue
    $flags = $variants[$v]
    clang-cl /nologo /std:c++20 /O2 /EHsc /MD @flags tools/audit/ftz_probe.cpp "/Fo$W\probe.obj" "/Fe$exe" 2>&1 | ForEach-Object { "$_" }
    "--- $v"
    if (Test-Path $exe) { & $exe state } else { "DOES NOT BUILD" }
  }
  clang-cl /nologo /std:c++20 /O2 /EHsc /MD tools/audit/ftz_probe.cpp "/Fo$W\probe.obj" "/Fe$W\plain.exe"
  "--- cost, ns per iteration, three processes"
  1..3 | ForEach-Object { & "$W\plain.exe" cost }
}
$out | Tee-Object docs/bench-evidence/2026-12-21-zen4-v1.3.0/fp-env-guard/ftz_startup.txt
```

- Four `state` blocks and three cost tables. `-Ofast` prints a deprecation
  warning. On x86 the flush bits read `0x8040` (DAZ and FTZ); one bit alone
  is `0x40` or `0x8000`, and is worth reporting.
- The state lines are the result and need no quiet machine. The cost table
  explains the guard timing already taken; run it with nothing else busy, on
  the Turbo power plan as for that timing.
- If a variant starts with a bit set, build that variant again with the
  flag on the compile step only (`/c`), then link without it, to see which
  step sets it.
- Not covered: a DLL built with `-ffast-math`, and MSVC `cl` (the probe
  needs GCC or Clang inline assembly).

Fill in Z's row of "FTZ by machine" in PLAN.md and mention the new file in
that folder's README.md. Ask the user before you commit and push.

## M (NEON): edge rows against Z (done 2026-12-22)

```sh
build-audit/edge_probe edges.txt m_neon.tsv --tiers=native
python tools/audit/hash_edges.py edges.txt m_neon.tsv \
    --expect tools/audit/z_edge_hashes.txt --as AVX3_ZEN4
```

`edge_probe` exits non-zero on any path mismatch, and when it evaluated no
row; check that `TOTAL rows evaluated` reads 87927. Expected: every function
equal to Z's AVX3_ZEN4 (an FMA tier, as NEON is). On Z the four FMA tiers
agree on every function; SSE4, SSSE3 and SSE2 differ from them in eight
(beta_p_inv, beta_q_inv, cos, digamma, erf, lgamma, sin, trigamma), all
within their bounds, because a fused multiply-add rounds once. A function that differs
is a finding: send its rows to Z for a row-level diff.

## I (GCC): flags, contraction and TSan (done 2026-12-22)

- Configure with GCC 13.3 and keep `compile_commands.json`
  (`-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`): every corvus TU should carry
  `-ffp-contract=off`.
- Consumer flags: a build configured with
  `-DCMAKE_CXX_FLAGS=-ffp-contract=fast` still shows `-ffp-contract=off`
  after it on every corvus TU (corvus's own flags come later and win), and
  its `edge_probe --tiers=all` hashes equal the default build's
  (`hash_edges.py` with `--expect` the other build's printed hashes). Also
  check the default build `--expect tools/audit/z_edge_hashes.txt`: SSE4,
  SSSE3 and SSE2 should equal Z's.
- Contraction A/B: Ivy Bridge has no FMA, so a row diff on its tiers cannot
  see contraction. GCC still compiles the AVX2 and AVX3 code, so count FMA
  instructions there instead: build `corvus` twice, once as is and once
  with `-ffp-contract=off` deleted from `CORVUS_FP_FLAGS` in a scratch
  copy of `CMakeLists.txt`, and count `vfmadd|vfmsub|vfnmadd|vfnmsub` in
  `objdump -d` of `libcorvus.a`. Expected: the default build has fewer;
  its count is the fusions requested in source (`ops::MulAdd`).
- ThreadSanitizer: configure with
  `-DCMAKE_CXX_FLAGS=-fsanitize=thread -DCMAKE_BUILD_TYPE=RelWithDebInfo`
  and run `setarch "$(uname -m)" -R build-audit/conc_probe 3000`. Expected: no
  TSan report and exit 0. `setarch -R` turns address randomization off for that
  process: without it GCC 13's runtime can stop before `main` with "unexpected
  memory mapping" (exit 66).
