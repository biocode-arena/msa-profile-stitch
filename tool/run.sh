#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$(dirname "$2")"
if [[ ! -x "$base/aligner" ]]; then
  g++ -O3 -std=c++17 -DNDEBUG -static-libstdc++ -static-libgcc "$base/main.cpp" -o "$base/aligner"
fi
exec "$base/aligner" "$1" "$2" "$3"
