#!/bin/sh
# compiles the shared library.  usage: sh build.sh [compiler]   (clang or gcc; no header files are needed)
# -ffp-contract=off is essential: every operation must be rounded once, as the interval arithmetic assumes.  Never use -ffast-math.
CXX=${1:-clang}
cd "$(dirname "$0")" || exit 1
FLAGS="-std=c++17 -O2 -march=native -ffp-contract=off -fno-exceptions -fno-rtti -fno-threadsafe-statics -shared"
case "$(uname -s)" in Linux*|Darwin*) FLAGS="$FLAGS -fPIC -lm";; esac
"$CXX" $FLAGS boxes.cpp -o boxes.dll && echo compiled
