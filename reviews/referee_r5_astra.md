# P35 Round 5 independent audit

Reviewed v1.1-quadtree-leaf-archive at ed11857eb1bd7bdd2ffc3df939e2da625fd25818. The previous cancellation objection is resolved. Uniform admissibility remains unproved. This is a certificate gap, not a counterexample to the conjecture.

## 1. Higher frequencies

Paper 506-510 matches C 4219-4258 on both half-minus-loss coefficients, pos_main, sliv_pen, pos_perim, ER_base and all four angular excesses, subject to outward rounding. Freezing these quantities indeed fixes perim exactly. The bulk slope, angular and turning-point loss estimates can reuse the threshold lower bounds on frequency. The endpoint and bulk saw terms decrease. Freezing both saw cutoffs per quadrature cell and the final turning-point cutoff leaves constant boundary terms plus positive inverse-frequency terms. The minimum preserves nonincrease.

**Major gap in the transition interval.** Write B1 = 2q cosh(2 mu1), Bc = 2q cosh(2 mu_cut), and F for normalized angular action. Expanding the stated perimeter formula, dI_sliv pays for F(Bc)-F(B1), so df_tr must pay for F(B1)-F(Bbk) to replace the bulk coefficient by -tau_sliv on the rest. For ma < 0.28, C 4098, 4113, 4196-4208, 4245-4247 and 4265 instead use a difference ending at 2q. For positive mu1, Bbk < 2q < B1. Freezing this difference does not account for (2q,B1). The same issue affects saw_s1. Supply an independent estimate covering this interval or correct the envelope and revalidate affected certificates.

For example, use the bounds of s08_m01_h06_q33 and ko=2500 as a formula check. With ma=0.2791666666666667, mb=0.2833333333333333, ha=1.716796875, hb=1.7359375, the 48-panel formula gives df1 about 0.01181 and df2 about 0.02984. At (ma,ha), even F(B1)-F(2q) exceeds 0.01272. Indeed the angular integrand difference sqrt(sinh(ma)^2+sin(t)^2)-sin(t) decreases, so two right rectangles give the lower bound exp(-ma-ha) times [sqrt(sinh(ma)^2+1/2)-sqrt(1/2)+cosh(ma)-1]. This numerical diagnostic does not identify the winning branch on an adaptive cell.

**Turning-point cutoff.** With v=(b-2q)/ko^2, the cut is exp(-2 mu2) sinh(mu_cut)^2. C 4143 starts at twice this value at the upper mu2 corner, while vh_min at 4093 and v_s at 2869 use the undoubled convention. Justify the first Bonnet piece with that larger lower endpoint or account for the skipped portion. Monotonicity of the resulting expression alone cannot do so.

**Vaaler and alternatives.** C 2425-2475 gives 2/ko + 4/sqrt(pi j c2_blk ko) in the uncapped case, not pure inverse square root as stated. The capped expression is correct and continuous at the switch. The initial sj_hi=1 contributes another weighted 1/ko. All terms including the tail are nonincreasing for fixed eta. The inner lift, fixed jump and decreasing quadrature terms at 1615-1686 and ancestor restriction with strict overlap at 3829-3890 check out. In 514, ko exp(-(ma+hb)) need not lower-bound k when mu1>ma. Explain the moving cut mu2-hc and bound k sinh(mu2-hc)^3 as a product using monotonicity of exp(-x) sinh(x-hc)^3, or use mb. The fixed decoupled error terms themselves are nonincreasing.

## 2. Angular estimate

The derivative identities, endpoint signs, integration by parts, quadratic integral and c_u, E_z1, E_z2 at 3318 and 3974 check out. Sturm separation fills the gap between positive Airy samples at 1002-1007 since pi/sqrt(1.984) exceeds the mesh. The positive-band chi_lo >= 0.8385 argument at paper 496 does not directly apply to the uniform routine at 3950-3955, which subtracts a cotangent term for both signs. A short common proof is available. Concavity of u' on the oscillatory interval gives u_z >= s_z u'_z/2. Hence w_z <= 1/(2 s_z sqrt(u_z)) <= sqrt(chi_hi/chi_lo)/(2 times 1.984^(3/2)) < 0.36 by the stated action test. This resolves the mathematical sign issue.

## 3. Evidence

All 70 hashes passed. Both isolated Python audits passed with NFAIL=0. All 21 Stage 4 parity rows match the O0 transcript, totaling 3,242 cells and 7,336,824 slabs. Each records three-way equality and zero UBSan error bytes. Hygiene records show zero FMA, hardware sqrt and x87 and no libm dependency. All 12 Stage 5 UBSan payloads match O0/O2 including the CELL details and Table 18 reaches and applicable hex words. All report zero diagnostic bytes. Checks 01, 02, 04 and 07 are children, the other eight archived leaves. The minimum of 47,665 archived hard pairs is +1.206326488e-06 at s02_m02_h09_q22023. Paper 582 correctly scopes it by C 3812-3818. Qualify “global minimum slack” at 525 likewise. Paper 635, intro 76 and provenance distinguish O0-only production Stages 2 and 3. No forbidden dashes in the five requested files. Read-only evidence review, no rebuild, heavy execution, repository edits or push.

SCORE: 7/10
VERDICT: MAJOR_GAP
CONVERGING: no
