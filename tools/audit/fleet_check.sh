#!/bin/bash
# A fleet machine's v1.3.0 checks in one run (macOS, Linux; README.md): gates,
# ULP reports against v1.2.1, edge rows against Z, run-time tier limits.
# usage: tools/audit/fleet_check.sh <work dir> <native tier> [<capped tier> ...]
#   K: AVX2 SSE4 SSSE3 SSE2     I: SSE4 SSSE3 SSE2     M: NEON
# Environment: CXX picks the compiler; PYTHON a Python with mpmath (python3).
# Every build goes in the work dir: a git-ignored folder in the repo, such as
# build-fleet. Use a different one per compiler. <work dir>/evidence gets what
# belongs in docs/bench-evidence/. A failed step is reported and the rest still
# run; the exit code is non-zero if any failed.
set -u
[ $# -ge 2 ] || { sed -n '4,5p' "$0"; exit 2; }
R=$(cd "$(dirname "$0")/../.." && pwd); A=$R/tools/audit
mkdir -p "$1" || exit 2; W=$(cd "$1" && pwd); shift
case $W/ in "$R"/*) git -C "$R" check-ignore -q "$W" || { echo "git does not ignore the work dir $W; use build-<name>"; exit 2; };; esac
E=$W/evidence; mkdir -p "$E"; PYTHON=${PYTHON:-python3}
[ -z "$(git -C "$R" status --porcelain --untracked-files=no)" ] || { echo "the checkout has local changes"; exit 2; }
"$PYTHON" -c 'import mpmath' || { echo "PYTHON=$PYTHON has no mpmath (README.md)"; exit 2; }
fail=0
say() { echo "$*" | tee -a "$E/summary.txt"; }
check() { if [ "$1" -eq 0 ]; then say "PASS  $2"; else say "FAIL  $2"; fail=1; fi; }
X86="HWY_AVX10_2|HWY_AVX3_SPR|HWY_AVX3_ZEN4|HWY_AVX3_DL|HWY_AVX3"
cap() { case $1 in # docs/ENVIRONMENT.md, per-tier validation recipe
  AVX2) echo "$X86";;                    SSE4) echo "$X86|HWY_AVX2";;
  SSSE3) echo "$X86|HWY_AVX2|HWY_SSE4";; SSE2) echo "$X86|HWY_AVX2|HWY_SSE4|HWY_SSSE3";;
  *) echo "no cap known for $1" >&2; exit 2;; esac; }
build() { # <source> <build dir> <cap or empty>
  cmake -S "$1" -B "$2" -G Ninja -DCMAKE_BUILD_TYPE=Release -DCORVUS_WERROR=ON \
    -DCORVUS_DISABLED_TARGETS="$3" && cmake --build "$2"; }

: > "$E/summary.txt"
say "corvus $(git -C "$R" rev-parse --short HEAD) against v1.2.1; $(uname -srm); tiers: $*"
OLD=$W/v1.2.1; mkdir -p "$OLD"; git -C "$R" archive v1.2.1 | tar -x -C "$OLD" || exit 2
NATIVE=$1
for t in "$@"; do
  c=""; [ "$t" = "$NATIVE" ] || c=$(cap "$t") || exit 2
  build "$R" "$W/new-$t" "$c" > "$E/build-$t.txt" 2>&1; b=$?
  build "$OLD" "$W/old-$t" "$c" > "$W/build-old-$t.txt" 2>&1; o=$?
  [ "$t" = "$NATIVE" ] && say "$(grep -h 'CXX compiler identification\|using system Highway\|fetched Highway' "$E/build-$t.txt" | tr '\n' ' ')"
  check $((b+o)) "$t: both trees build (compiler warnings: $(grep -c 'warning:' "$E/build-$t.txt"))"
  [ $((b+o)) -eq 0 ] || continue
  CORVUS_EXPECT_TARGET=$t ctest --test-dir "$W/new-$t" --output-on-failure > "$E/ctest-$t.txt" 2>&1
  check $? "$t: $(grep 'tests passed' "$E/ctest-$t.txt")"
  CORVUS_EXPECT_TARGET=$t ctest --test-dir "$W/new-$t" -V -R '^(fp_env|edge_paths|compiler_floor|target_limit)$' > "$E/named-$t.txt" 2>&1
  grep -q 'fp_env: .* functions, .* 0 failures' "$E/named-$t.txt"; check $? "$t: fp_env ran, not skipped"
  "$A/ulp_compare.sh" "$OLD" "$W/old-$t" "$R" "$W/new-$t" "$t" "$W/ulp-$t" > "$E/ulp-$t.txt" 2>&1
  check $? "$(tail -1 "$E/ulp-$t.txt")"
  mkdir -p "$E/ulp-reports"
  for f in "$W/ulp-$t/new"/*.txt; do /bin/cp -f "$f" "$E/ulp-reports/$t-$(basename "$f")"; done
done

# Edge rows: one process per tier through limit_target(), side by side. Where
# the compiler's baseline is above SSE2 (AppleClang on x86-64: SSSE3), an
# uncapped build has no SSE2 tier: those rows come from an SSE2-capped build,
# and limit_target(SSE2) must be refused.
capped=""
case " $* " in *" SSE2 "*)
  "${CXX:-c++}" -dM -E -x c++ /dev/null | grep -q '__SSSE3__' && capped=SSE2;; esac
{ cmake -S "$A" -B "$W/audit" -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build "$W/audit"; } > "$E/build-audit.txt" 2>&1
check $? "tools/audit builds"
"$PYTHON" -B "$A/gen_edges.py" "$R" > "$W/edges.txt"; check $? "edge rows generated"
P=$W/audit/edge_probe
if [ -n "$capped" ]; then
  { cmake -S "$A" -B "$W/audit-$capped" -G Ninja -DCMAKE_BUILD_TYPE=Release -DCORVUS_DISABLED_TARGETS="$(cap $capped)" &&
    cmake --build "$W/audit-$capped"; } > "$E/build-audit-$capped.txt" 2>&1
  check $? "tools/audit builds, capped to $capped (not in this compiler's uncapped build)"
fi
if [ -x "$P" ]; then
  for t in "$@"; do (
    p=$P; how=--limit=$t
    [ "$t" = "$capped" ] && { p=$W/audit-$t/edge_probe; how=--tiers=native; }
    "$p" "$W/edges.txt" "$W/edge-$t.tsv" $how > "$E/edge-$t.txt" 2>&1; echo $? > "$W/edge-$t.rc" ) & done
  wait
  for t in "$@"; do
    how=--limit; [ "$t" = "$capped" ] && how="in the capped build"
    check "$(cat "$W/edge-$t.rc")" "$t: edge_probe $how, $(grep 'TOTAL' "$E/edge-$t.txt" | tr '\n' ' ')"
    as=$t; [ "$t" = NEON ] && as=AVX3_ZEN4
    "$PYTHON" -B "$A/hash_edges.py" "$W/edges.txt" "$W/edge-$t.tsv" --expect "$A/z_edge_hashes.txt" --as $as > "$E/hash-$t.txt" 2>&1
    check $? "$t against Z's $as: $(tail -1 "$E/hash-$t.txt")"
    "$PYTHON" -B "$A/hash_edges.py" "$W/edges.txt" "$W/edge-$t.tsv" >> "$E/edge_hashes.txt"
  done
  # Every other name must be refused (exit 2): nothing above the native tier,
  # and nothing that is not compiled in.
  for t in AVX3_ZEN4 AVX3_DL AVX3 AVX2 SSE4 SSSE3 SSE2 NEON NEON_WITHOUT_AES EMU128 SCALAR; do
    [ "$t" = "$capped" ] || case " $* " in *" $t "*) continue;; esac
    "$P" "$W/edges.txt" "$W/refused.tsv" --limit=$t --paths=0 > /dev/null 2>&1; x=$?
    [ $x -eq 2 ]; check $? "limit_target($t) refused (exit $x)"
  done
fi
say "$([ $fail -eq 0 ] && echo 'ALL PASS' || echo 'SOME FAILED: keep the output, do not work around it')"
exit $fail
