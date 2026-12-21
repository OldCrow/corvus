#!/bin/sh
# usage: build.sh <corvus build dir> <source.cpp> <out exe> [extra flags]
# Links a probe against the already-built libcorvus in <build dir> (same flags/sanitizers).
B=$1; S=$2; O=$3; shift 3
ROOT=$(cd "$(dirname "$0")/.." && pwd)
clang++ -std=c++20 -O2 -ffp-contract=off -fno-fast-math -I"$ROOT/include" -I/opt/homebrew/opt/highway/include "$@" "$S" "$B/libcorvus.a" -L/opt/homebrew/opt/highway/lib -lhwy -o "$O"
