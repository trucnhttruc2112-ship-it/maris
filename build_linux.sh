#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
cxx=${CXX:-g++}
out=${1:-bin}
mkdir -p -- "$out"
flags=(-O3 -DNDEBUG)
"$cxx" "${flags[@]}" -std=c++20 -pthread -Iengines/dgqt/include -Iengines/dgqt/third_party \
    engines/dgqt/src/*.cpp -o "$out/dgqt_orig"
"$cxx" "${flags[@]}" -std=c++17 -D_USE_MATH_DEFINES engines/hkt/main.cpp -o "$out/hkt_orig"
"$cxx" "${flags[@]}" -std=c++17 -D_USE_MATH_DEFINES -pthread -Isrc -Iengines/it/clipper \
    engines/it/main.cpp engines/it/clipper/clipper.{engine,offset,rectclip}.cpp -o "$out/it_safe"
"$cxx" "${flags[@]}" -std=c++17 -pthread src/supervisor_linux.cpp -o "$out/nestra_ultimate"
"$cxx" "${flags[@]}" -std=c++17 src/validate_main.cpp -o "$out/nestra_validate"
