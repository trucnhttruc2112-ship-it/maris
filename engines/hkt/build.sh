#!/bin/bash
# Biên dịch bộ giải. Dùng: solver/build.sh   → tạo solver/nest
set -e
cd "$(dirname "$0")"
g++ -O2 -march=native -std=c++17 -o nest main.cpp
echo "Đã tạo $(pwd)/nest"
