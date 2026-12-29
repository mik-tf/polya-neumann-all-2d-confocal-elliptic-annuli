# P35 Round 6 independent referee report

Reviewed v1.1-quadtree-leaf-archive at 61418729317ca0bdeaaaf6e40304f291e8a81cf5. The R5 missing integral, factor of two, angular sign and reporting corrections check out. Two issues prevent acceptance of the full certificate. Neither establishes a counterexample to the conjecture.

## 1. Transition bound

C 4241-4252 correctly encloses the added integral. For A = sinh(mu1), t = sin(eta), the rationalized integrand sqrt(A^2+t^2)-t increases in A, decreases in t and is at most A. Substitution of upper sinh(mb), its upward squared value in both occurrences, and the lower panel sine squared is safe by monotonicity of the entire quotient. The cap handles zero. QUAD_W/pi = 2/512 accounts for the 4/pi factor. The upper exponential uses the lower mu2. The directed sum is independent of ko. C 4421 adds it before both sliv_pen and saw_s1/saw_s2 use df_tr, including ma below 0.28.

**Remaining fixed-cutoff error.** Paper 508-510 fixes beta = b_bk below eps2_lo. C 4414-4421 takes the minimum of df1 and df2. For epsilon = exp(-2 mu2), the squared-radicand shift to 2q is (epsilon-beta)/2. The elementary square-root bound gives sqrt(2(epsilon-beta)). C uses sqrt(2 eps2_hi del_bk), which ignores the box spread.

For example, take strip 2 root m00 h00, [0,0.0125] x [1.2,1.2896875], ko = 5120. Then q_lo is about 484634, del_bk about 0.00574583 and wmax about 0.04815. At (0,1.2), set x = (1-beta/epsilon)/2 = 0.09476356 approximately and t = asin(sqrt(x)). The action gap to 2q is at least

    (4/pi) exp(-1.2) [1-cos(t) - (x/2) log(tan(t/2))] > 0.05217.

Integrate sin on [0,t] and bound the difference on [t,pi/2] below by x/(2 sin). Here B1 = 2q. Even df2 plus the full upper cap 2 exp(-1.2) sinh(0.0125) is below 0.03983. This refutes the stated uniform fixed-cutoff bound. It does not show this candidate won on a terminal cell. A direct repair is to drop df2 or use the outward upper difference eps2_hi minus b_bk and revalidate. Alternatively prove a geometry-dependent cutoff with the same certified alpha bound, including rounding, throughout the argument.

## 2. Turning point and angular estimates

C 4295 now uses the correct undoubled lower endpoint. The decoupled v_s lower bound follows from (1-exp(-2(mu2-hc)))^2 exp(-2hc)/4. F' decreases pointwise in v. The magnitude of the radial phase derivative decreases by both the shrinking z interval and the increasing denominator. On each truncated dyadic interval Bonnet first removes F' at the left endpoint. Changing phase and applying Bonnet to the reciprocal slope costs at most 1/psi'(right). The periodic saw primitive has oscillation 1/8. This works for partial intervals too. C 4142-4167 rounds the lower u endpoint up, uses eps2_lo for the larger denominator and right rectangles. C 4169-4197 bounds both factors separately by the maxima of (1 minus epsilon)^2/4 and (1 plus epsilon)^2/4 before subtracting l2_d and adding z squared. Thus the moving cut leaves exactly l2_d at the top. Both callers bound that piece by half its width times F' at vh_min minus l2_d.

For an admissible frozen witness the perimeter is constant. The boundary costs are fixed, the Bonnet and endpoint costs decrease inversely with ko and the bulk saw decreases as its inverse square root. Minima preserve nonincrease. Vaaler gives 2/ko + 4/sqrt(pi j c2 ko) below the cap and 2/ko + 2 delta/(j c2) + 2/(pi delta ko) at delta = 1/4, continuous at the switch. Initial sj_hi contributes a weighted 1/ko. The tail decreases. The decoupled product has derivative exp(-x) sinh^2(x-hc) times (3 cosh(x-hc) minus sinh(x-hc)), positive in range.

Paper 496 correctly integrates the chord of the concave u' to give u_z >= s_z u'_z/2. The Airy lower zero and action test give w_z <= sqrt(chi_hi/chi_lo)/(2 times 1.984^(3/2)) < (3.642/1.8629)/(2 times 2.7945) < 0.36 for either sign in both routines. This avoids the previous sign dependence.

## 3. Evidence and remaining coverage gap

The tail log totals recompute to 48,646 leaves, 42,822 whole, 3,318 direct, 2,506 subgrid, zero violations and PASS. C 3866-3885 selects hard_kr by most slabs then largest kt. C 3893-3946 allows siblings to lower targets and stop independently. A new tail starting by hard_kr therefore need not overlap every sibling's old finite scan. Even a whole-leaf tail at that frequency leaves this question open. Of 44,916 TSV rows identical to ed11857, 44,818 contain multiple cells. Strip 1 alone reports zero direct reruns and 3,439 leaves. Identical rows alone do not prove which runs took place. The aggregate log supplies neither per-cell reaches nor a common lower bound on them. Provide final-code reruns for affected leaves or verify each new tail against the minimum finite reach on its corresponding region. The paper correctly qualifies the archived slack at 525 and 582, but that qualification cannot establish overlap.

The strip summary and Stage 4 transcript audits reproduced their logs byte for byte. PARTITION_VERIFY_PASS comes from stage5_partition_verify.py, separately passed 13/13. TSV hashes, per-strip Lean lists and replay totals agree at 48,646 leaves, 859,659 cells and 4,865,446,212 slabs. The minimum decoded hard-pair difference is +4.1541127757227514e-05 at s02_m03_h01_q001. Lean checks 41541/10^9 from the rounded decimals. BUILD_LOG, axioms and nine leanchecker logs record exit 0 with only standard axioms in the listing. Lean checks the assembly and arithmetic conditional on external evidence.

All 21 Stage 4 rows match O0 with 3,242 cells, 7,336,824 slabs, three-way parity, zero diagnostic bytes, zero FMA, hardware sqrt and x87, and no libm dependency. The 12 Stage 5 payloads agree across the parity and UBSan logs with zero diagnostics, including the CELL details. Table 18 reaches and applicable hex words agree. The build log passes O0/O2 for Stage 1 and ref24. It does not document their claimed UBSan runs. All 71 listed hashes passed. Neither the four named texts nor extracted PDF texts contained forbidden dashes. Both PDFs reflect the updated counts and slack. The main PDF repeats the unresolved coverage claim. Read-only review of sources, Python audits and archived evidence only. No heavy rerun, repository edits or push.

SCORE: 7/10
VERDICT: MAJOR_REVISION
CONVERGING: yes
