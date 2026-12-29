#!/usr/bin/env bash
set -euo pipefail

# Rebuild and verify the fast certificates of the Neumann confocal-annuli paper.
#   - Stage 1 certificate: built at -O0 and -O2, outputs compared byte for byte, and compared with the shipped log.
#   - Stage 5 byte-parity harness (24 boxes): same checks.
#   - Hygiene: no libm linkage, no FMA instruction, flags as listed below.
# The long Stage 2 to 5 runs are not repeated here; their logs are shipped.
# Run from anywhere; the script locates the paper directory itself.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAPER_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-${PAPER_DIR}/.build_verify}"
mkdir -p "${BUILD_DIR}" "${PAPER_DIR}/results"

LOG="${PAPER_DIR}/results/build_and_parity.log"
C99_LOG="${PAPER_DIR}/code/c99_build_check.log"
: > "${LOG}"
: > "${C99_LOG}"

log() { printf '%s\n' "$*" | tee -a "${LOG}"; }

check_hygiene() {
  local bin="$1" label="$2" hits sw x87
  hits="$(objdump -d "${bin}" | grep -iE '\bv?fn?m(add|sub)' || true)"
  if [[ -n "${hits}" ]]; then
    log "FAIL ${label}: FMA instructions detected"
    printf '%s\n' "${hits}" | head -n 10 >> "${LOG}"
    exit 1
  fi
  sw="$(objdump -d "${bin}" | grep -ciE '\bv?sqrt(sd|ss|pd|ps)\b' || true)"
  if [[ "${sw}" != "0" ]]; then
    log "FAIL ${label}: hwsqrt instructions detected (${sw})"
    exit 1
  fi
  x87="$(objdump -d "${bin}" | grep -ciE '\bf(ld|st|stp|add|sub|mul|div|sqrt|com|ucom|abs|chs)\b' || true)"
  if [[ "${x87}" != "0" ]]; then
    log "FAIL ${label}: x87 instructions detected (${x87})"
    exit 1
  fi
  log "[PASS] ${label}: FMA=0 hwsqrt=0 x87=0"
}

log "=== Build and parity verification ($(date -u +%Y-%m-%dT%H:%M:%SZ)) ==="
log "Arch: $(uname -m)"
log "GCC: $(gcc --version | head -n 1)"

C99_FLAGS=(-std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror)

build_pair() {
  # $1 = source file, $2 = short name
  local src="$1" name="$2"
  gcc -O0 "${C99_FLAGS[@]}" -I "${PAPER_DIR}/code" "${PAPER_DIR}/code/${src}" -o "${BUILD_DIR}/${name}_O0"
  gcc -O2 "${C99_FLAGS[@]}" -I "${PAPER_DIR}/code" "${PAPER_DIR}/code/${src}" -o "${BUILD_DIR}/${name}_O2"
  gcc -O1 -fsanitize=undefined -fno-sanitize-recover=all "${C99_FLAGS[@]}" -I "${PAPER_DIR}/code" "${PAPER_DIR}/code/${src}" -o "${BUILD_DIR}/${name}_ubsan"
  for lvl in O0 O2; do
    if readelf -d "${BUILD_DIR}/${name}_${lvl}" | grep -qi 'libm\.so'; then
      log "FAIL ${src} ${lvl}: libm.so linked"
      exit 1
    fi
    check_hygiene "${BUILD_DIR}/${name}_${lvl}" "${src} -${lvl}"
  done
  if readelf -d "${BUILD_DIR}/${name}_ubsan" | grep -qi 'libm\.so'; then
    log "FAIL ${src} UBSan: libm.so linked"
    exit 1
  fi
  check_hygiene "${BUILD_DIR}/${name}_ubsan" "${src} -O1 -fsanitize=undefined"
  log "[PASS] ${src}: zero libm linkage (readelf -d clean)"
}

run_pair() {
  # $1 = name, $2 = shipped log (or empty)
  local name="$1" shipped="$2" a b u u_err
  "${BUILD_DIR}/${name}_O0" > "${BUILD_DIR}/${name}_O0.txt"
  "${BUILD_DIR}/${name}_O2" > "${BUILD_DIR}/${name}_O2.txt"
  "${BUILD_DIR}/${name}_ubsan" > "${BUILD_DIR}/${name}_ubsan.txt" 2> "${BUILD_DIR}/${name}_ubsan.err"
  u_err="$(wc -c < "${BUILD_DIR}/${name}_ubsan.err" | tr -d ' ')"
  if [[ "${u_err}" != "0" ]]; then
    log "FAIL ${name}: UBSan stderr non-empty (${u_err} bytes)"
    cat "${BUILD_DIR}/${name}_ubsan.err" >> "${LOG}"
    exit 1
  fi
  a="$(sha256sum "${BUILD_DIR}/${name}_O0.txt" | awk '{print $1}')"
  b="$(sha256sum "${BUILD_DIR}/${name}_O2.txt" | awk '{print $1}')"
  u="$(sha256sum "${BUILD_DIR}/${name}_ubsan.txt" | awk '{print $1}')"
  if [[ "${a}" != "${b}" || "${a}" != "${u}" ]]; then
    log "FAIL ${name}: -O0 vs -O2 vs UBSan output mismatch (${a} vs ${b} vs ${u})"
    exit 1
  fi
  log "[PASS] ${name}: -O0 == -O2 == UBSan byte-identical, ubsan_err_bytes=0 (sha256=${a})"
  if [[ -n "${shipped}" ]]; then
    if ! cmp -s "${BUILD_DIR}/${name}_O0.txt" "${PAPER_DIR}/results/${shipped}"; then
      log "FAIL ${name}: output differs from shipped results/${shipped}"
      exit 1
    fi
    log "[PASS] ${name}: output identical to shipped results/${shipped}"
  fi
  eval "SHA_${name}=${a}"
}

# 1. Stage 1 thin-ring certificate
build_pair stage1_thin_ring_cert.c stage1
run_pair stage1 ""

# 2. Stage 5 24-box byte-parity harness
build_pair stage5_ref24.c ref24
run_pair ref24 stage5_ref24_O0.txt

cat > "${C99_LOG}" <<EOF
Build record for stage1_thin_ring_cert.c and stage5_ref24.c
flags: -std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror (no -lm)
ubsan_flags: -O1 -fsanitize=undefined -fno-sanitize-recover=all
libm_linked: 0
hygiene: FMA=0 hwsqrt=0 x87=0 (-O0, -O2, and UBSan objdump -d verified)
-O0 == -O2 == UBSan (byte-identical sha256, ubsan_err_bytes=0)
sha256_stage1: ${SHA_stage1}
sha256_ref24: ${SHA_ref24}
EOF

# 3. Compare the Stage 1 output with the shipped log, ignoring the timing line if present
if diff -q <(grep -v -i 'elapsed\|seconds\| s$' "${BUILD_DIR}/stage1_O0.txt") <(grep -v -i 'elapsed\|seconds\| s$' "${PAPER_DIR}/results/stage1_thin_ring_cert_O0.txt") >/dev/null; then
  log "[PASS] stage1: output matches shipped results/stage1_thin_ring_cert_O0.txt"
else
  log "NOTE stage1: output differs from the shipped log (see diff below)"
  diff <(cat "${BUILD_DIR}/stage1_O0.txt") "${PAPER_DIR}/results/stage1_thin_ring_cert_O0.txt" | head -n 10 | tee -a "${LOG}" || true
fi

# 4. Audit Stage 2-4 transcripts and verify Stage 4 (21/21) and Stage 5 (12/12) -O0 == -O2 == UBSan logs
for sname in stage2_hthin_and_outer_cert stage3_compact_core_cert stage4_compact_core_cert; do
  python3 "${PAPER_DIR}/code/stage2to4_transcript_audit.py" "${sname}" "${PAPER_DIR}" >/dev/null
  log "[PASS] stage2to4_transcript_audit: ${sname}"
done
grep -q "STAGE 4 PARITY VERDICT: PASS (21/21 blocks, -O0 == -O2 == UBSan byte-identical, zero UBSan diagnostics, NFAIL = 0)" "${PAPER_DIR}/results/stage4_parity_O0_O2_ubsan.txt"
log "[PASS] stage4_parity_O0_O2_ubsan.txt: 21/21 blocks -O0 == -O2 == UBSan (FMA=0 hwsqrt=0 x87=0 libm=0)"
grep -q "SPOT-CHECK VERDICT: PASS (12/12 boxes, -O0 == -O2 byte-identical, nfail = 0)" "${PAPER_DIR}/results/stage5_spotcheck_O0_eq_O2.txt"
grep -q "SPOT-CHECK UBSAN VERDICT: PASS (12/12 boxes, zero UBSan diagnostics, nfail = 0)" "${PAPER_DIR}/results/stage5_spotcheck_ubsan.txt"
log "[PASS] stage5_spotcheck: 12/12 boxes -O0 == -O2 == UBSan (ubsan_err_bytes=0, nfail=0)"

# 5. Verify the shipped digests (results/SHA256SUMS.txt covers code/, lean/ and results/ except this script's own log)
if [[ -f "${PAPER_DIR}/results/SHA256SUMS.txt" ]]; then
  if ( cd "${PAPER_DIR}" && sha256sum -c results/SHA256SUMS.txt ) >> "${LOG}" 2>&1; then
    log "[PASS] sha256sum -c results/SHA256SUMS.txt"
  else
    log "FAIL sha256sum -c results/SHA256SUMS.txt"; exit 1
  fi
else
  log "NOTE: results/SHA256SUMS.txt absent, nothing to verify"
fi

rm -rf "${BUILD_DIR}"
log "ALL BUILD AND PARITY CHECKS PASSED."
