#!/bin/bash
# Closing criterion 4: every gate that prints a ULP report, run on two build
# trees, each with its own reference files; output and exit codes compared.
# usage: tools/audit/ulp_compare.sh <old source> <old build> <new source> <new build> <tier> <out dir>
# The gate list is read from the new tree's ci.yml (the macOS NEON job's "ULP
# report" step), so this adds no list to keep in step. Writes
# <out>/old/<gate>.txt and <out>/new/<gate>.txt. Exit 1 on any difference, any
# non-zero gate, or a gate count other than 18.
set -u
[ $# -eq 6 ] || { sed -n '4p' "$0"; exit 2; }
abs() { (cd "$1" && pwd) || exit 2; }
OS=$(abs "$1") && OB=$(abs "$2") && NS=$(abs "$3") && NB=$(abs "$4") || exit 2
TIER=$5; mkdir -p "$6/old" "$6/new" || exit 2; OUT=$(abs "$6")
export CORVUS_EXPECT_TARGET=$TIER
GATES=$(awk '/name: macOS arm64 \(NEON\)/ {j=1}
             j && /name: ULP report/ {s=1; next}
             s && /^  *# ---|^  [a-z]/ {exit}
             s' "$NS/.github/workflows/ci.yml" |
        sed -e ':a' -e '/\\$/{N;s/\\\n */ /;ba' -e '}' | grep -oE '\./build/tests/test_.*')
n=0; differ=0; bad=0
while read -r exe refs; do
  t=${exe##*/}
  # $refs is a list of space-free repo paths and is meant to split.
  (cd "$OS" && "$OB/tests/$t" $refs) > "$OUT/old/$t.txt" 2>&1 < /dev/null; a=$?
  (cd "$NS" && "$NB/tests/$t" $refs) > "$OUT/new/$t.txt" 2>&1 < /dev/null; b=$?
  n=$((n+1)); v=same
  if [ $a -ne $b ] || ! cmp -s "$OUT/old/$t.txt" "$OUT/new/$t.txt"; then v=DIFFERS; differ=$((differ+1)); fi
  if [ $a -ne 0 ] || [ $b -ne 0 ]; then bad=$((bad+1)); fi
  echo "$t: exit $a/$b, $(grep -c '' "$OUT/new/$t.txt") lines, $v"
done <<< "$GATES"
echo "$TIER: $n gates, $differ differ, $bad with a non-zero exit"
[ $n -eq 18 ] && [ $differ -eq 0 ] && [ $bad -eq 0 ]
