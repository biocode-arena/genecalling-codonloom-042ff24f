#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="${SCRIPT_DIR}/build"
mkdir -p "${BUILD_DIR}"

CXX_BIN="${CXX:-g++}"
CXXFLAGS=(-O3 -std=c++17 -Wall -Wextra -Wpedantic -pthread)
LDFLAGS=(-pthread)

if "${CXX_BIN}" -static-libstdc++ -static-libgcc -x c++ - -o /dev/null <<<'int main(){return 0;}' 2>/dev/null; then
    LDFLAGS+=(-static-libstdc++ -static-libgcc)
fi

"${CXX_BIN}" "${CXXFLAGS[@]}" \
    "${SCRIPT_DIR}/src/main.cpp" \
    "${SCRIPT_DIR}/src/fasta.cpp" \
    "${SCRIPT_DIR}/src/models.cpp" \
    "${SCRIPT_DIR}/src/dp.cpp" \
    "${SCRIPT_DIR}/src/genetic_code.cpp" \
    "${SCRIPT_DIR}/src/trainer.cpp" \
    -o "${BUILD_DIR}/codonloom" \
    "${LDFLAGS[@]}"
