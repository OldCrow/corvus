#!/bin/bash
# Cost of the FTZ/DAZ entry guard (#137): bench_span1 before the guard, after it,
# and after it with FTZ on, in alternating rounds, each run gated by
# tools/quiet_bench.sh.
# usage: tools/audit/guard_bench.sh <before build> <after build> <tier> <out dir>
# Environment: MAXAMB (gate, percent, default 8), ROUNDS (3), SAMPLE (10 s
# windows), SUSPEND (process names to SIGSTOP while a run gates and measures and
# to SIGCONT after each round; EMPTY by default: ask the user first).
# Writes r<N>_{before,after,after_ftz}.txt, their .log, run.log and
# environment.txt; then run guard_medians.py <out dir>. Three gates failed in a
# row stop the sitting (exit 4). A quiet_bench folder already in a build tree is
# moved aside, not deleted.
set -u
[ $# -eq 4 ] || { sed -n '5p' "$0"; exit 2; }
T=$(cd "$(dirname "$0")/.." && pwd)
BEFORE=$(cd "$1" && pwd) && AFTER=$(cd "$2" && pwd) || exit 2
TIER=$3; mkdir -p "$4" || exit 2; O=$(cd "$4" && pwd)
MAXAMB=${MAXAMB:-8}; ROUNDS=${ROUNDS:-3}; SAMPLE=${SAMPLE:-10}; SUSPEND=${SUSPEND:-}
command -v caffeinate > /dev/null && caffeinate -is -w $$ &

log() { echo "$(date -u '+%FT%TZ') $*" | tee -a "$O/run.log"; }
hold() { for d in $SUSPEND; do pkill "-$1" -u "$(id -u)" -x "$d"; done; }
trap 'hold CONT' EXIT
trap 'exit 1' INT TERM

run_item() { # <label> <build> <ftz: 0|1>
  local label=$1 b=$2 rc fails=0
  if [ "$3" = 1 ]; then export CORVUS_BENCH_FTZ=1; else unset CORVUS_BENCH_FTZ; fi
  while :; do
    hold STOP
    /bin/rm -rf "$b/quiet_bench"
    "$T/quiet_bench.sh" -b "$b" -t "$TIER" -m "$MAXAMB" -s "$SAMPLE" -w 5 bench_span1 > /dev/null 2>&1; rc=$?
    [ $rc -eq 3 ] || break
    hold CONT; fails=$((fails+1))
    log "$label: gate failed ($fails of 3); busiest: $(grep -A5 'top consumers' "$b/quiet_bench/quiet_bench.log" | tail -5 | awk '{n=$2; sub(/.*\//,"",n); printf "%s%% %s; ", $1, n}')"
    [ $fails -ge 3 ] && { log "STOPPED: three gates failed in a row"; exit 4; }
    sleep 120
  done
  /bin/cp -f "$b/quiet_bench/quiet_bench_bench_span1.txt" "$O/$label.txt"
  /bin/cp -f "$b/quiet_bench/quiet_bench.log" "$O/$label.log"
  log "$label: rc=$rc $(grep -E 'gate passed|noise before|target=' "$O/$label.log" | sed 's/^[^ ]* //' | tr '\n' ';')"
  [ $rc -eq 0 ] || { log "STOPPED: bench failed"; exit $rc; }
}

for b in "$BEFORE" "$AFTER"; do
  [ -x "$b/tests/bench_span1" ] || { echo "no bench_span1 in $b"; exit 2; }
  [ -d "$b/quiet_bench" ] && /bin/mv "$b/quiet_bench" "$b/quiet_bench.prior-$(date +%Y%m%d%H%M%S)"
done
{
  echo "before: $BEFORE"; echo "after:  $AFTER ($(git -C "$T" rev-parse --short HEAD 2>/dev/null))"
  echo "tier $TIER, gate $MAXAMB%, $ROUNDS rounds, $(uname -srm)"
  grep -h 'CMAKE_CXX_COMPILER:\|CMAKE_BUILD_TYPE:\|CMAKE_CXX_FLAGS:' "$AFTER/CMakeCache.txt"
  echo "suspended during runs: ${SUSPEND:-none}"
  cksum "$BEFORE/tests/bench_span1" "$AFTER/tests/bench_span1"
} > "$O/environment.txt"
log "start"
r=1
while [ $r -le "$ROUNDS" ]; do
  if [ $((r % 2)) = 0 ]; then
    run_item r${r}_after "$AFTER" 0; run_item r${r}_after_ftz "$AFTER" 1; run_item r${r}_before "$BEFORE" 0
  else
    run_item r${r}_before "$BEFORE" 0; run_item r${r}_after "$AFTER" 0; run_item r${r}_after_ftz "$AFTER" 1
  fi
  hold CONT; r=$((r+1))
done
log "DONE"
