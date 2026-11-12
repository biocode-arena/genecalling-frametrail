#!/usr/bin/env bash
# Builds the FrameTrail binary next to this script (one C++17 file, no dependencies).
set -uo pipefail
cd "$(dirname "$0")"
FLAGS="-O3 -std=c++17 -pthread -fno-math-errno"
for cxx in "${CXX:-}" g++ c++ x86_64-conda-linux-gnu-g++ clang++; do
  [ -n "$cxx" ] || continue
  command -v "$cxx" >/dev/null 2>&1 || continue
  if "$cxx" $FLAGS -static-libstdc++ -static-libgcc -o frametrail src/frametrail.cpp 2>/dev/null ||
     "$cxx" $FLAGS -o frametrail src/frametrail.cpp; then
    echo "built $(pwd)/frametrail with $cxx"
    exit 0
  fi
done
echo "build failed: no working C++ compiler" >&2
exit 1
