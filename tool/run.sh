#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: $0 <genome.fna> <out.gff3> [threads]" >&2
    exit 1
fi

GENOME_PATH="$1"
OUT_PATH="$2"
THREADS="${3:-1}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${SCRIPT_DIR}/build/codonloom"

if [[ ! -x "${BIN}" ]]; then
    echo "Error: compiled binary not found at ${BIN}; run build.sh first." >&2
    exit 1
fi

exec "${BIN}" "${GENOME_PATH}" "${OUT_PATH}" "${THREADS}"
