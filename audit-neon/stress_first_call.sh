#!/bin/sh
# usage: stress_first_call.sh <exe> <processes> <threads> <rounds>
# Fresh process per iteration; prints a summary and any TSan/mismatch output.
EXE=$1; P=${2:-200}; T=${3:-8}; R=${4:-3}
bad=0; tsan=0; i=0
while [ $i -lt $P ]; do
  out=$("$EXE" --threads $T --rounds $R 2>&1); rc=$?
  case "$out" in *ThreadSanitizer*) tsan=$((tsan+1)); echo "$out" | head -40;; esac
  [ $rc -ne 0 ] && { bad=$((bad+1)); echo "rc=$rc: $out" | head -5; }
  i=$((i+1))
done
echo "processes=$P threads=$T rounds=$R nonzero_exit=$bad tsan_reports=$tsan"
