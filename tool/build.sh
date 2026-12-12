#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
g++ -O3 -DNDEBUG -std=c++17 -fopenmp -pthread assembler.cpp -o meridian
