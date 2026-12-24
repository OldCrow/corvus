#!/bin/bash
# Which build turns flush-to-zero on at startup, and what a switch costs (#137).
# usage: tools/audit/ftz_startup.sh <compiler> [...]   e.g. g++-13 clang++-18
# Run it on a quiet machine for the cost table; the state lines do not care.
set -u
SRC=$(cd "$(dirname "$0")" && pwd)/ftz_probe.cpp
W=$(mktemp -d) || exit 1
trap '/bin/rm -rf "$W"' EXIT
echo 'extern "C" int probe_plugin() { return 1; }' > "$W/plugin.cpp"
fail=0
for CXX in "$@"; do
  echo "=== $("$CXX" --version | head -1); $(uname -sm)"
  B="-std=c++20 -O2 -ffp-contract=off -pthread"
  variant() { # <label> <compile flags> <link flags>
    if "$CXX" $B $2 -c "$SRC" -o "$W/p.o" 2> "$W/err" &&
       "$CXX" $B $3 "$W/p.o" -o "$W/p" 2>> "$W/err"; then
      echo "--- $1"; "$W/p" state || fail=1
    else echo "--- $1: DOES NOT BUILD"; head -5 "$W/err"; fail=1; fi
  }
  variant "plain" "" ""
  variant "-ffast-math, compile and link" "-ffast-math" "-ffast-math"
  variant "-ffast-math, compile only" "-ffast-math" ""
  variant "-Ofast, compile and link" "-Ofast" "-Ofast"
  # A plain program that loads a shared library linked with -ffast-math.
  # --no-as-needed: the program calls nothing in it, and it must still load.
  if "$CXX" $B -ffast-math -fPIC -shared "$W/plugin.cpp" -o "$W/libplugin.so" 2> "$W/err"; then
    L="$W/libplugin.so -Wl,-rpath,$W"
    [ "$(uname)" = Linux ] && L="-Wl,--no-as-needed $L"
    variant "plain program, shared library linked with -ffast-math" "" "$L"
  else echo "--- shared library: DOES NOT BUILD"; head -5 "$W/err"; fail=1; fi
  variant "plain (again, for the cost table)" "" "" > /dev/null
  echo "--- cost, ns per iteration, three processes"
  for i in 1 2 3; do "$W/p" cost || fail=1; done
done
exit $fail
