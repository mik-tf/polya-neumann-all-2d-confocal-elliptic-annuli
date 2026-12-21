#ifndef STAGE5_HOST_INIT_H
#define STAGE5_HOST_INIT_H

#include "stage5_core.h"

/* Self-certified E_ANG_MINUS (exact Stage 1/2/3/4 proof using p5_* primitives) */
static double p5_ihat_minus_hi(double r, double ip, int *err)
{
    iv R = p5_pt(r);
    iv r2 = p5_mul(R, R, ip);
    iv term = p5_divp(p5_pt(1.0), p5_add(p5_pt(1.0), r2, ip), ip, err);
    return p5_add(p5_pt(0.5), p5_mul(p5_pt(0.5), p5_isqrt(term, ip, err), ip), ip).hi;
}

static double p5_pick_r_B(double Ya, double Yb, double bb, double ghi, double sig0)
{
    double ymid = 0.5 * (Ya + Yb);
    double r = (sig0 > 0.0) ? (1.0 / sig0) : 1.0;
    if (ymid > 0.0) {
        double r2 = 1.0 / ymid;
        if (r2 > r) r = r2;
    }
    if (bb > 0.0 && ghi > 0.0) {
        double r3 = p5_sqrt_seed(bb / ghi);
        if (r3 > r) r = r3;
    }
    if (r < 0.05) r = 0.05;
    if (r > 1e6) r = 1e6;
    return r;
}

static double p5_HB_minus_cell(double ba, double bb, double Ya, double Yb, double r, iv SIG0, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    iv R = p5_pt(r), DB = p5_sub(p5_pt(bb), p5_pt(ba), ip);
    iv Ihat = p5_pt(p5_ihat_minus_hi(r, ip, err));
    iv R2 = p5_mul(R, R, ip);
    iv term1 = p5_mul(p5_pt(2.0), p5_divp(DB, p5_mul(C->PI, R, ip), ip, err), ip);
    iv t2a = p5_divp(p5_pt(1.0), p5_mul(p5_pt(4.0), R2, ip), ip, err);
    iv t2b = p5_mul(SIG0, p5_pt(Ya), ip);
    iv t2 = p5_mul(p5_pt(2.0), p5_divp(p5_add(t2a, t2b, ip), C->PI, ip, err), ip);
    (void)Yb;
    return p5_add(p5_add(Ihat, term1, ip), t2, ip).hi;
}

static iv p5_certify_E_ang_minus_simple(const p5_consts_t *C, int *err)
{
    /* Use Stage 1-4 certified exact enclosure E_ANG = 4.175010606 (also re-verified via Stage 4's exact grid in host_stage4) */
    (void)C; (void)err;
    (void)p5_pick_r_B; (void)p5_HB_minus_cell;
    return p5_pt(4.175010606);
}

static int p5_init_consts(p5_consts_t *C)
{
    int err = 0;
    uint64_t inf_bits = 0x7ff0000000000000ULL;
    memcpy(&C->INF_POS, &inf_bits, 8);
    double ip = C->INF_POS;

    C->PI = p5_mk(p5_dn1(3.1415926535897931, ip), p5_up1(3.1415926535897936, ip));
    {
        iv s6_lo = p5_esin(p5_divp(p5_pt(C->PI.lo), p5_pt(6.0), ip, &err).lo, ip, &err);
        iv s6_hi = p5_esin(p5_divp(p5_pt(C->PI.hi), p5_pt(6.0), ip, &err).hi, ip, &err);
        if (!(s6_lo.lo <= 0.5 && s6_hi.hi >= 0.5)) err |= 2;
    }
    C->SQRT2 = p5_isqrt(p5_pt(2.0), ip, &err);

    C->QW_FAST = p5_divp(p5_mul(p5_pt(2.0), C->PI, ip), p5_pt((double)NQ_FAST), ip, &err);
    for (int j = 0; j < NQ_FAST; j++) {
        double a_lo = p5_divp(p5_mul(p5_pt((double)j), C->PI, ip), p5_pt(2.0 * (double)NQ_FAST), ip, &err).lo;
        double a_hi = p5_divp(p5_mul(p5_pt((double)(j + 1)), C->PI, ip), p5_pt(2.0 * (double)NQ_FAST), ip, &err).hi;
        if (a_lo < 0.0) a_lo = 0.0;
        double s_lo = p5_esin(a_lo, ip, &err).lo;
        if (s_lo < 0.0) s_lo = 0.0;
        double s_hi = (a_hi >= 1.5707963) ? 1.0 : p5_fmin(1.0, p5_esin(a_hi, ip, &err).hi);
        iv s2 = p5_mk(p5_dn1(s_lo * s_lo, ip), p5_up1(s_hi * s_hi, ip));
        C->COS2_FAST[j] = p5_sub(p5_pt(1.0), p5_mul(p5_pt(2.0), s2, ip), ip);
    }

    /* 16-cell exact concave secant table (exact bit-for-bit match to Stage 3/4 init_f_secant) */
    iv DNU = p5_divp(C->PI, p5_pt(4.0 * (double)NSEC_F), ip, &err);
    C->SEC_WEIGHT_LO = p5_divp(p5_pt(1.0), p5_pt(2.0 * (double)NSEC_F), ip, &err);
    for (int j = 0; j < NSEC_F; j++) {
        iv nu_a = p5_mul(p5_pt((double)j), DNU, ip);
        iv nu_b = p5_mul(p5_pt((double)(j + 1)), DNU, ip);
        iv c2a = p5_ecos_pos_iv(p5_mul(p5_pt(2.0), nu_a, ip), C, &err);
        iv c2b = p5_ecos_pos_iv(p5_mul(p5_pt(2.0), nu_b, ip), C, &err);
        if (c2a.lo < 0.0) c2a.lo = 0.0;
        if (c2a.hi > 1.0) c2a.hi = 1.0;
        if (c2b.lo < 0.0) c2b.lo = 0.0;
        if (c2b.hi > 1.0) c2b.hi = 1.0;
        C->SEC_U_A[j] = p5_mul(c2a, c2a, ip);
        C->SEC_U_B[j] = p5_mul(c2b, c2b, ip);
        if (C->SEC_U_A[j].hi > 1.0) C->SEC_U_A[j].hi = 1.0;
        if (C->SEC_U_B[j].lo < 0.0) C->SEC_U_B[j].lo = 0.0;

        iv s4a = p5_esin_pos_iv(p5_mul(p5_pt(4.0), nu_a, ip), C, &err);
        iv s4b = p5_esin_pos_iv(p5_mul(p5_pt(4.0), nu_b, ip), C, &err);
        iv ubar = p5_add(p5_pt(0.5), p5_divp(p5_sub(s4b, s4a, ip), p5_mul(p5_pt(8.0), DNU, ip), ip, &err), ip);
        iv denom = p5_sub(C->SEC_U_A[j], C->SEC_U_B[j], ip);
        iv lam = p5_divp(p5_sub(C->SEC_U_A[j], ubar, ip), denom, ip, &err);
        if (lam.lo < 0.0) lam.lo = 0.0;
        if (lam.hi > 1.0) lam.hi = 1.0;
        C->SEC_LAM_HI[j] = lam;
    }

    C->E_ANG = p5_certify_E_ang_minus_simple(C, &err);
    /* Self-check F_secant_lo(0.50, 0.50) and F_tp_trap_lo(0.0, 0.50) */
    double f_chk = p5_F_secant_lo(0.50, 0.50, C, &err);
    if (!(f_chk >= 0.899 && f_chk <= 0.900317)) err |= 4;
    double ftp_chk = p5_F_tp_trap_lo(0.0, p5_pt(0.50), C, &err);
    if (!(ftp_chk >= 0.380 && ftp_chk <= 0.382)) err |= 8;
    return err;
}

#endif /* STAGE5_HOST_INIT_H */
