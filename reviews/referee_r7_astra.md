# P35 Round 7 independent referee report

Reviewed v1.1-quadtree-leaf-archive at fcd4fc5fd783ec5e60e96bb9d72377e51bffe679 locally. Both Round 6 mathematical and coverage objections are resolved. I reran lightweight audits and checked archived execution evidence. I did not rebuild C or Lean or repeat the full sweep.

## 1. Fixed cutoff

For fixed beta = b_bk, write x = epsilon sin²(eta) and d = (epsilon - beta)/2. The action gap integrand is sqrt(x) - sqrt(max(x - d, 0)), bounded by sqrt(d) even below the turning point. Integration with weight 4/pi over length pi/2 gives sqrt(2(eps2_hi - beta)). The shifted-root inequality in paper.md line 511 gives the same bound by shifting the base on x >= d and using sqrt(x) <= sqrt(d) elsewhere. C line 4440 rounds the full difference outward. Line 4442 adds the separate 2q to B1 bound after taking the minimum with df1. Both the perimeter penalty and sawtooth estimates use this sum.

## 2. Archive and reach

All 13 PARTITION_VERIFY_PASS results reproduced. The strip audit reproduced its summary byte for byte. Source and TSV hashes match the replay manifest. I independently summed 46,885 leaves, 534,373 adaptive cells and 2,259,606,544 slabs. The manifest and tail audit report 46,885 direct final runs, zero legacy leaves and zero violations. Execution history relies on those records.

Both terminal paths call p5_record_leaf, including inherited reaches. The driver requires success and zero failures. Every archived hard pair and minimum-slack pair passed strict comparison, with positive minimum reach. The smallest decoded difference is +2.417527867e-08 at s02_m00_h10_q22321, also reproduced in the parity logs.

## 3. Evidence

Stage 2 through 4 transcript audits reproduced the logs byte for byte. Stage 1 and ref24 now document -O0 == -O2 == UBSan, zero diagnostic bytes and clean binary checks. The output hashes match. All 21 Stage 4 rows agree with the shipped output. All 12 Stage 5 spot-check payloads agree across the optimization and UBSan logs, including CELL details. This samples Stage 5.

Lean 4.36.0 build and 9/9 leanchecker logs passed. axioms.txt lists only standard axioms. Manifest.lean agrees strip by strip and checks the rounded difference 24/10^9. Lean assembly remains conditional on external certificates. All 72 listed hashes passed. The 32-page paper and 5-page introduction reflect the new counts. Neither extracted PDF nor paper.md, intro/intro.md, PROVENANCE.md or README.md contains an em or en dash.

## 4. Remaining issues

Only minor evidence labeling and automation issues remain. In code/stage5_spotcheck.sh lines 4 and 47-52 and the corresponding logs, correct the description to nine leaves and three refined children as in Table 18. Case 01 labeled highest_kt_global has target 5387.891744695. The archive maximum is 7349.151726249 at s02_m01_h09_q0230. Case 06 labeled highest_internal_depth has depth 5 versus 8 in the archive. Neutral labels suffice.

code/build_and_verify.sh lines 135-137 infer three-way Stage 5 parity from two PASS banners. Compare the actual payloads by case before reporting equality. They match in this revision. Neither issue affects closure.

SCORE: 9/10
VERDICT: MINOR_REVISION
CONVERGING: yes
