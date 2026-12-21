#!/usr/bin/env bash
# Build one zero-libm C99 interval certifier at -O0 (no FMA, no builtins, round-toward
# directed modes inside the source) and print its report on stdout.
# Usage: c99_cert.sh <source-stem> <scratch-dir>      e.g. c99_cert.sh stage1_thin_ring_cert /scratch
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEM="${1:?source stem}"
OUT="${2:?scratch dir}"
mkdir -p "$OUT"
F=(-std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror)
gcc -O0 "${F[@]}" -I "$HERE" "$HERE/$STEM.c" -o "$OUT/$STEM"
"$OUT/$STEM"
