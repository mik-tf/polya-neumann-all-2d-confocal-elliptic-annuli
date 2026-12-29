#!/usr/bin/env bash
# Stage 5 sampled re-run: build stage5_final_closure_cert.c at -O0 and at -O2 with the zero-libm,
# zero-FMA C99 flags, re-certify twelve sampled boxes (nine archived production leaves and three
# refined child sub-boxes of archived leaves, matching Table 18) with both binaries, and require
# byte-identical reports. stage5_leaf_coords.c rebuilds each quadtree box's four doubles from the
# strip table and the binary midpoints and prints them with %.17g, so atof reads back the same
# doubles. The output is deterministic (no timings), so it is compared as text with
# results/stage5_spotcheck_O0_eq_O2.txt. Exit 0 only if every box passes.
# Usage: stage5_spotcheck.sh <scratch-dir>
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${1:?scratch dir}"
mkdir -p "$OUT"
STEM=stage5_final_closure_cert
F=(-std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror)
gcc -O0 "${F[@]}" -I "$HERE" "$HERE/$STEM.c" -o "$OUT/${STEM}_O0"
gcc -O2 "${F[@]}" -I "$HERE" "$HERE/$STEM.c" -o "$OUT/${STEM}_O2"
gcc -O0 "${F[@]}" "$HERE/stage5_leaf_coords.c" -o "$OUT/stage5_leaf_coords"

# The certifier and the leaf generator include no project header, so these two files are the whole source.
MATHH=$(cat "$HERE/$STEM.c" "$HERE/stage5_leaf_coords.c" | grep -c '#include *<math.h>' || true)
FMA0=$(objdump -d "$OUT/${STEM}_O0" | grep -ciE '\bv?fn?m(add|sub)[0-9]*' || true)
FMA2=$(objdump -d "$OUT/${STEM}_O2" | grep -ciE '\bv?fn?m(add|sub)[0-9]*' || true)
SQ0=$(objdump -d "$OUT/${STEM}_O0" | grep -ciE '\bv?sqrt(sd|ss|pd|ps)\b' || true)
SQ2=$(objdump -d "$OUT/${STEM}_O2" | grep -ciE '\bv?sqrt(sd|ss|pd|ps)\b' || true)
X870=$(objdump -d "$OUT/${STEM}_O0" | grep -ciE '\bf(ld|st|stp|add|sub|mul|div|sqrt|com|ucom|abs|chs)\b' || true)
X872=$(objdump -d "$OUT/${STEM}_O2" | grep -ciE '\bf(ld|st|stp|add|sub|mul|div|sqrt|com|ucom|abs|chs)\b' || true)
N0=$(readelf -d "$OUT/${STEM}_O0" | sed -n 's/.*(NEEDED).*\[\(.*\)\]/\1/p' | sort | paste -sd, -)
N2=$(readelf -d "$OUT/${STEM}_O2" | sed -n 's/.*(NEEDED).*\[\(.*\)\]/\1/p' | sort | paste -sd, -)

echo "STAGE 5 INDEPENDENT CPU -O0 == -O2 BYTE-IDENTICAL SPOT-CHECK"
echo "Selection: 12 boxes (9 archived leaves + 3 refined child sub-boxes 01, 02, 07, matching Table 18)"
echo "Compiler flags: gcc -std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror (-O0 vs -O2, zero -lm)"
echo "Binary hygiene: math.h includes=$MATHH NEEDED_O0=[$N0] NEEDED_O2=[$N2] FMA_O0=$FMA0 FMA_O2=$FMA2 hwsqrt_O0=$SQ0 hwsqrt_O2=$SQ2 x87_O0=$X870 x87_O2=$X872"
# The leaf generator must carry the certifier's 13-row strip table verbatim.
rows() { grep -oE '\{ *[0-9]+, [0-9.]+, [0-9.]+, [0-9.]+, [0-9.]+, [0-9]+, [0-9]+\}' "$1" | tr -d ' '; }
TABLE=MATCH
if [ "$(rows "$HERE/$STEM.c")" != "$(rows "$HERE/stage5_leaf_coords.c")" ] || [ "$(rows "$HERE/$STEM.c" | wc -l)" != 13 ]; then TABLE=MISMATCH; fi
echo "Strip table in stage5_leaf_coords.c: $TABLE"
BAD=0
if [ "$TABLE" != MATCH ] || [ "$MATHH" != 0 ] || [ "$FMA0" != 0 ] || [ "$FMA2" != 0 ] || [ "$SQ0" != 0 ] || [ "$SQ2" != 0 ] || [ "$X870" != 0 ] || [ "$X872" != 0 ] || [ "$N0" != "libc.so.6" ] || [ "$N2" != "libc.so.6" ]; then
  BAD=1
fi
echo

# name | quadtree id (a bare cell id sNN_mMM_hHH is run as a whole root cell with --cell)
BOXES=(
"strip4_child_q5_a|s04_m00_h07_q32112"
"deepest_q6_strip2|s02_m02_h04_q223211"
"focal_slit_strip2_high_kt|s02_m00_h09_q22002"
"focal_slit_strip1|s01_m00_h31_q202"
"lowest_slack_global|s02_m00_h10_q22321"
"strip6_sample_q2|s06_m01_h04_q02"
"strip4_hardest|s04_m00_h07_q32133"
"strip6_hardest|s06_m01_h12_q2"
"strip8_hardest|s08_m02_h11_q23"
"strip9_hardest|s09_m03_h18_q0"
"strip10_hardest|s10_m05_h15_q0"
"strip13_hardest|s13_m00_h07"
)
N=${#BOXES[@]}
i=0
for spec in "${BOXES[@]}"; do
  i=$((i + 1))
  IFS='|' read -r name qid <<< "$spec"
  if [[ "$qid" == *_q* ]]; then
    args="--box $("$OUT/stage5_leaf_coords" "$qid")"
  else
    IFS=_ read -r s m h <<< "$qid"
    args="--cell $((10#${s#s})) $((10#${m#m})) $((10#${h#h}))"
  fi
  # shellcheck disable=SC2086
  "$OUT/${STEM}_O0" $args > "$OUT/box${i}_O0.txt" & p0=$!
  # shellcheck disable=SC2086
  "$OUT/${STEM}_O2" $args > "$OUT/box${i}_O2.txt" & p2=$!
  rc0=0; rc2=0
  wait "$p0" || rc0=$?
  wait "$p2" || rc2=$?
  same=False
  cmp -s "$OUT/box${i}_O0.txt" "$OUT/box${i}_O2.txt" && same=True
  verdict=PASS
  if [ "$same" != True ] || [ "$rc0" != 0 ] || [ "$rc2" != 0 ]; then verdict=FAIL; BAD=1; fi
  printf '[%02d/%02d] %s | %-25s | %-22s | O0==O2:%s rc_O0=%d rc_O2=%d\n' "$i" "$N" "$verdict" "$name" "$qid" "$same" "$rc0" "$rc2"
  sed 's/^/    /' "$OUT/box${i}_O0.txt"
done
echo
if [ "$BAD" = 0 ]; then echo "SPOT-CHECK VERDICT: PASS ($N/$N boxes, -O0 == -O2 byte-identical, nfail = 0)"; else echo "SPOT-CHECK VERDICT: FAIL"; exit 1; fi
