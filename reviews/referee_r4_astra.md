# P35 Round 4 referee report

Reviewed local v1.1-quadtree-leaf-archive at 051cc92e350ccd38af9f72cdc8a7110d85bfd920. Both specified Round 3 blockers pass. I cannot sign off on all #64 retro-audit checks. The remaining mathematical gap concerns the proof for all higher frequencies, not the partition. No separate #64 checklist was present in the checkout.

## Findings

1. **Major, paper.md 496 to 498.** The claimed monotonicity argument uses c_bulk = 1 - tau_bulk. The unified tail in code/stage5_final_closure_cert.c 4219 to 4284 uses 0.5 - tau_bulk. Even after correcting that constant, increasing c_bulk and c_tp does not imply their difference increases. Both also enter the subtracted sliver penalty. Decreasing E_tp_mid can increase the edge excess max(0, E_tp_edg - E_tp_mid). The stated termwise argument therefore does not establish the implemented bound for every k_o above the threshold. Prove a uniform bound by fixing the successful witness, including cutoffs and loss bounds at the threshold, and showing each remains admissible for larger frequencies, or regroup and prove the required signed inequalities. Account for the alternate tail routines selected at lines 4301 to 4316. The archive cannot establish this implication on its own. This is a gap in the written proof, not a counterexample.
2. **Repairable, paper.md 492.** u' = 4q sin(2 eta) need not be monotone after the first zero. For positive alpha and large q that zero precedes pi/4. Use the decreasing weight w = u'/(4u^(3/2)) instead. Indeed u'^2 = a^2 + 16q alpha u - 4u^2 gives 2u u'' - 3u'^2 < 0 on the oscillatory interior. Starting the sine phase at zero, integration by parts gives integral w d(sin^2 theta) >= 0. The remaining loss is bounded by integral u' du/(16u^(5/2)) from u_z to the endpoint. Using u' <= a + 4 sqrt(q u) gives a/(24u_z^(3/2)) + sqrt(q)/(4u_z), recovering the displayed constants with u_z >= c_u a^(2/3). State this lower bound and define c_u as in C lines 3318 and 3974.
3. **Reporting.** Lines 25, 508 and 584 call the spot checks leaves. Eight match archived IDs. Checks 01, 02, 04 and 07 are children of archived leaves. All 12 coordinates, printed reaches and applicable hex words match Table 18 and the O0/O2 log, including the minimum. That log does not document UBSan. Stage 4 parity beyond O0 is also author-reported. Qualify intro/intro.md 76 given the O0-only production runs for Stages 2 and 3. At paper.md 565 specify the minimum over archived hard pairs. C lines 3812 to 3818 select by slab count then target, so the archive cannot show a minimum across every adaptive cell.

## Verified evidence

- Stage 4 lines 3098 to 3105 and 3151 handle the uncertain cosine sign with the upper epsilon endpoint and round the 2 sqrt(2) denominator down. The radial loss algebra, periodic index, slit face lengths and Lemma 2.5 scope agree with the stated repairs. All three isolated transcript audits reproduced the logs byte for byte. Stage 4 has 21 blocks, 3,242 cells, 7,336,824 slabs and NFAIL = 0.
- All 13 expected-strip partition checks and the strip summary audit passed. Independent TSV aggregation matched manifest hashes, per-strip totals, Lean arrays and summary. There are 47,665 leaves, 845,917 cells and 4,809,011,388 slabs. The minimum archived difference is +1.206326488e-06 at s02_m02_h09_q22023.
- All 68 SHA256SUMS entries passed. Nine archived Lean 4.36.0 checker records report exit 0. The 15 axiom reports use at most propext, Classical.choice and Quot.sound. The master theorem remains conditional. Manifest.core_covered alone compares areas. GluingCover supplies the coverage argument. All four requested prose files have zero em or en dashes.
- Fast read-only checks only. No C or Lean rebuild, repository edits or push. Score uses 4 points for archive integrity, 2 for Lean and reproducibility evidence, 3 for mathematical justification and 1 for reporting. Awarded 4, 2, 1 and 0 respectively.

SCORE: 7/10
VERDICT: MAJOR_GAP
CONVERGING: no
