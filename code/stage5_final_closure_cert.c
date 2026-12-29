/*
 * stage5_final_closure_cert.c
 *
 * Self-contained zero-libm, zero-FMA C99 outward-rounded interval certifier for
 * Stage 5 Final Closure:
 *   Neumann Polya Conjecture for 2D Confocal Elliptic Annuli Omega(mu_1, mu_1 + h)
 *   (explicitly including the doubly-connected focal-slit ellipse mu_1 = 0).
 *
 * Closes 100% of the Stage 4 remaining compact core K_rem = 2.215200 (covered with
 * strict overlap across 13 strips totaling 2.215875 sq units, K_rem -> 0.0) by
 * combining all Stage 4 zero-libm analytical lemmas with:
 *   1. Outward-rounded Angular Airy-Prufer band and uniform lower bounds
 *      (angular_airy_band_c_lo, angular_airy_uniform_c_lo) lifting the angular
 *      Maslov constant across turning-point modes.
 *   2. Unified Stage 5 Stage 4 outer crossover (find_p5_best_kout0) re-evaluated
 *      on subdivided boxes.
 *   3. Balanced Weyl-area + outer-eccentricity/rho axis selection during adaptive
 *      box subdivision, preventing degenerate mu_1-only splitting at large h.
 *
 * Build (zero libm, zero FMA, -O0 == -O2 byte-identical):
 *   gcc -std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror -O0 -o stage5_cert_O0 stage5_final_closure_cert.c
 *   gcc -std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror -O2 -o stage5_cert_O2 stage5_final_closure_cert.c
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef struct { double lo, hi; } iv;

static long nfail = 0;
static double INF_POS;

static double up1(double x)
{
    uint64_t b;
    if (x != x || x == INF_POS) return x;
    if (x == 0.0) { b = 1ULL; memcpy(&x, &b, 8); return x; }
    memcpy(&b, &x, 8);
    if (x > 0.0) b++; else b--;
    memcpy(&x, &b, 8);
    return x;
}

static double dn1(double x) { return -up1(-x); }
static double fmin_(double a, double b) { return a < b ? a : b; }
static double fmax_(double a, double b) { return a > b ? a : b; }
static double fabs_(double a) { return a < 0.0 ? -a : a; }

static iv mk(double a, double b) { iv r; r.lo = a; r.hi = b; return r; }
static iv pt(double a) { iv r; r.lo = a; r.hi = a; return r; }
static iv add(iv a, iv b) { iv r; r.lo = -up1(-(a.lo + b.lo)); r.hi = up1(a.hi + b.hi); return r; }
static iv sub(iv a, iv b) { iv r; r.lo = -up1(-(a.lo - b.hi)); r.hi = up1(a.hi - b.lo); return r; }

static iv mul(iv a, iv b)
{
    double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    double mn0 = (p0 < p1) ? p0 : p1, mn1 = (p2 < p3) ? p2 : p3;
    double mx0 = (p0 > p1) ? p0 : p1, mx1 = (p2 > p3) ? p2 : p3;
    iv r;
    r.lo = -up1(-((mn0 < mn1) ? mn0 : mn1));
    r.hi = up1((mx0 > mx1) ? mx0 : mx1);
    return r;
}

static iv divp(iv a, iv b)
{
    iv r, inv_b;
    if (!(b.lo > 0.0)) { nfail++; r.lo = 0.0; r.hi = 1e300; return r; }
    inv_b.lo = -up1(-(1.0 / b.hi));
    inv_b.hi = up1(1.0 / b.lo);
    return mul(a, inv_b);
}

static iv div_nz(iv a, iv b)
{
    /* Division when 0 is strictly outside b (either b.lo > 0 or b.hi < 0) */
    if (b.lo > 0.0) return divp(a, b);
    if (b.hi < 0.0) {
        iv nb, na;
        nb.lo = -b.hi; nb.hi = -b.lo;
        na.lo = -a.hi; na.hi = -a.lo;
        return divp(na, nb);
    }
    nfail++;
    return mk(-1e300, 1e300);
}

static double sqrt_seed(double x)
{
    uint64_t b;
    double y;
    if (x <= 0.0) return 0.0;
    memcpy(&b, &x, 8);
    b = (b >> 1) + 0x1ff8000000000000ULL;
    memcpy(&y, &b, 8);
    for (int i = 0; i < 4; i++) y = 0.5 * (y + x / y);
    return y;
}

static double sqrt_lo(double x)
{
    if (x <= 0.0) return 0.0;
    double y = sqrt_seed(x);
    for (int k = 0; k < 16 && up1(y * y) > x; k++) y = dn1(y);
    for (int k = 0; k < 16 && up1(up1(y) * up1(y)) <= x; k++) y = up1(y);
    if (!(up1(y * y) <= x)) { nfail++; return 0.0; }
    return y;
}

static double sqrt_hi(double x)
{
    if (x <= 0.0) return 0.0;
    double y = sqrt_seed(x);
    for (int k = 0; k < 16 && dn1(y * y) < x; k++) y = up1(y);
    for (int k = 0; k < 16 && y > 0.0 && dn1(dn1(y) * dn1(y)) >= x; k++) y = dn1(y);
    if (!(dn1(y * y) >= x)) { nfail++; return 1e300; }
    return y;
}

static iv isqrt(iv a)
{
    return mk(a.lo <= 0.0 ? 0.0 : sqrt_lo(a.lo), a.hi <= 0.0 ? 0.0 : sqrt_hi(a.hi));
}

static double cbrt_seed(double x)
{
    uint64_t b;
    double y;
    if (x <= 0.0) return 0.0;
    memcpy(&b, &x, 8);
    b = b / 3ULL + 0x2a9f789390000000ULL;
    memcpy(&y, &b, 8);
    for (int i = 0; i < 8; i++) y = (2.0 * y + x / (y * y)) / 3.0;
    return y;
}

static double cbrt_lo(double x)
{
    if (x <= 0.0) return 0.0;
    double y = cbrt_seed(x);
    for (int k = 0; k < 24 && up1(up1(y * y) * y) > x; k++) y = dn1(y);
    if (!(up1(up1(y * y) * y) <= x)) { nfail++; return 0.0; }
    return y;
}

static double cbrt_hi(double x)
{
    if (x <= 0.0) return 0.0;
    double y = cbrt_seed(x);
    for (int k = 0; k < 24 && dn1(dn1(y * y) * y) < x; k++) y = up1(y);
    if (!(dn1(dn1(y * y) * y) >= x)) { nfail++; return 1e300; }
    return y;
}

static iv icbrt(iv a)
{
    return mk(a.lo <= 0.0 ? 0.0 : cbrt_lo(a.lo), a.hi <= 0.0 ? 0.0 : cbrt_hi(a.hi));
}

static iv eexp(double x)
{
    int k = 0;
    double y = x;
    iv s, t, R;
    if (x == 0.0) return pt(1.0);
    if (x < 0.0) return divp(pt(1.0), eexp(-x));
    while (y > 0.0625) { y *= 0.5; k++; }
    s = pt(1.0);
    t = pt(1.0);
    for (int n = 1; n <= 14; n++) {
        t = divp(mul(t, pt(y)), pt((double)n));
        s = add(s, t);
    }
    R = divp(mul(t, pt(y)), pt(15.0));
    s = add(s, mk(0.0, mul(pt(2.0), R).hi));
    while (k-- > 0) s = mul(s, s);
    return s;
}

static iv eexp_iv(iv x)
{
    return mk(eexp(x.lo).lo, eexp(x.hi).hi);
}

static iv esin(double x)
{
    if (x <= 0.0) return pt(0.0);
    iv s = pt(x), t = pt(x), x2 = mul(pt(x), pt(x));
    for (int k = 1; k <= 12; k++) {
        t = divp(mul(t, x2), pt((double)(2 * k) * (double)(2 * k + 1)));
        s = (k & 1) ? sub(s, t) : add(s, t);
    }
    t = divp(mul(t, x2), pt(26.0 * 27.0));
    return add(s, mk(-t.hi, t.hi));
}

static iv PI, SQRT2, C_PLUS;
static iv E_ANG;
#define NCOS_Q 4096
static iv COS_Q_TAB[NCOS_Q + 1];
static iv COS_Q_STEP, COS_Q_INV_STEP;

static double cos_q_hi(double t_lo)
{
    if (t_lo <= 0.0) return 1.0;
    iv HPI = mul(pt(0.5), PI);
    if (t_lo >= HPI.hi) return 0.0;
    if (t_lo >= HPI.lo) return up1(HPI.hi - t_lo);
    int idx = (int)dn1(t_lo * COS_Q_INV_STEP.lo);
    if (idx < 0) idx = 0;
    if (idx > NCOS_Q) idx = NCOS_Q;
    while (idx > 0 && up1((double)idx * COS_Q_STEP.hi) > t_lo) idx--;
    return COS_Q_TAB[idx].hi;
}

static double cos_q_lo(double t_hi)
{
    if (t_hi <= 0.0) return 1.0;
    double pi2_lo = mul(pt(0.5), PI).lo;
    if (t_hi >= pi2_lo) return 0.0;
    int idx = (int)up1(t_hi * COS_Q_INV_STEP.hi) + 1;
    if (idx < 0) idx = 0;
    if (idx > NCOS_Q) idx = NCOS_Q;
    while (idx < NCOS_Q && dn1((double)idx * COS_Q_STEP.lo) < t_hi) idx++;
    return COS_Q_TAB[idx].lo;
}
static iv VAALER_2C3, VAALER_SUM_JC, VAALER_OSC_C;

/* sin(theta) for arbitrary theta >= 0 via quadrant reduction into [0, pi/2] */
static iv esin_pos_iv(iv th)
{
    /* Use midpoint + Lipschitz |sin(a) - sin(b)| <= |a - b| */
    double m = 0.5 * (th.lo + th.hi);
    double rad = up1(fmax_(th.hi - m, m - th.lo));
    /* Reduce m modulo 2*pi using PI enclosure */
    long long q = (long long)(m / (2.0 * PI.hi));
    if (q < 0) q = 0;
    iv rem = sub(pt(m), mul(pt((double)q), mul(pt(2.0), PI)));
    while (rem.hi > 2.0 * PI.lo) {
        q++;
        rem = sub(pt(m), mul(pt((double)q), mul(pt(2.0), PI)));
    }
    if (rem.lo < 0.0) rem.lo = 0.0;
    double rm = 0.5 * (rem.lo + rem.hi);
    double rrad = up1(rad + up1(fmax_(rem.hi - rm, rm - rem.lo)));
    /* Evaluate sin(rm) in [0, 2*pi] by quadrant */
    iv val;
    if (rm <= 0.5 * PI.lo) {
        val = esin(rm);
    } else if (rm <= PI.lo) {
        iv arg = sub(PI, pt(rm));
        double am = 0.5 * (arg.lo + arg.hi);
        double ar = up1(fmax_(arg.hi - am, am - arg.lo));
        val = esin(am < 0.0 ? 0.0 : am);
        rrad = up1(rrad + ar);
    } else if (rm <= 1.5 * PI.lo) {
        iv arg = sub(pt(rm), PI);
        double am = 0.5 * (arg.lo + arg.hi);
        double ar = up1(fmax_(arg.hi - am, am - arg.lo));
        iv sv = esin(am < 0.0 ? 0.0 : am);
        val = mk(-sv.hi, -sv.lo);
        rrad = up1(rrad + ar);
    } else {
        iv arg = sub(mul(pt(2.0), PI), pt(rm));
        double am = 0.5 * (arg.lo + arg.hi);
        double ar = up1(fmax_(arg.hi - am, am - arg.lo));
        iv sv = esin(am < 0.0 ? 0.0 : am);
        val = mk(-sv.hi, -sv.lo);
        rrad = up1(rrad + ar);
    }
    return add(val, mk(-rrad, rrad));
}

/* cos(theta) = sin(theta + pi/2) for theta >= 0 */
static iv ecos_pos_iv(iv th)
{
    return esin_pos_iv(add(th, mul(pt(0.5), PI)));
}

/* Certify 3-term Beurling-Selberg / Vaaler sawtooth inequality:
 *   x - floor(x) - 1/2 <= C3 + Q3(x)  for all x in R,
 * where Q3(x) = sum_{j=1}^3 [ c_j sin(2 pi j x) + d_j cos(2 pi j x) ],
 * with Vaaler coefficients c_j and Fejer weights d_j = (1/4)*(1 - j/4). */
static void certify_vaaler_p3(void)
{
    const double c1 = -0.2670774715459477, c2 = -0.0795774715459477, c3 = -0.0170774715459477;
    const double d1 = 0.1875, d2 = 0.1250, d3 = 0.0625;
    const int NV = 32768;
    double max_c3 = -1e300;
    iv TWO_PI = mul(pt(2.0), PI);
    for (int i = 0; i < NV; i++) {
        double xa = (double)i / (double)NV;
        double xb = (double)(i + 1) / (double)NV;
        iv X = mk(xa, xb);
        iv t1 = mul(TWO_PI, X);
        iv t2 = mul(pt(2.0), t1);
        iv t3 = mul(pt(3.0), t1);
        iv q3 = add(add(mul(pt(c1), esin_pos_iv(t1)), mul(pt(d1), ecos_pos_iv(t1))),
                add(add(mul(pt(c2), esin_pos_iv(t2)), mul(pt(d2), ecos_pos_iv(t2))),
                    add(mul(pt(c3), esin_pos_iv(t3)), mul(pt(d3), ecos_pos_iv(t3)))));
        /* On (0, 1), s(x) = x - 0.5 <= xb - 0.5; at x = 0, s(0) = -0.5 <= C3 + Q3(0) = 0.125 + 0.375 = +0.5 */
        double diff_hi = up1(up1(xb - 0.5) - q3.lo);
        if (diff_hi > max_c3) max_c3 = diff_hi;
    }
    if (!(max_c3 >= 0.125 && max_c3 < 0.127)) nfail++;
    VAALER_2C3 = pt(up1(2.0 * max_c3));
    /* sum_{j=1}^3 j (|c_j| + |d_j|) for Lipschitz shift from 2*vartheta/pi to F/2 */
    iv sjc = add(add(pt(-c1 + d1), mul(pt(2.0), pt(-c2 + d2))), mul(pt(3.0), pt(-c3 + d3)));
    VAALER_SUM_JC = pt(sjc.hi);
    /* (4 / pi) * sum_{j=1}^3 (|c_j| + |d_j|) / j for Double-Bonnet oscillatory bound */
    iv sc_div_j = add(add(pt(-c1 + d1), divp(pt(-c2 + d2), pt(2.0))), divp(pt(-c3 + d3), pt(3.0)));
    VAALER_OSC_C = pt(mul(divp(pt(4.0), PI), sc_div_j).hi);
}

/* Part 1A: Certify E_ANG across all q >= 0, all b in R (upgraded Q1 = 2.00) */
static double ihat_minus_hi(double r)
{
    iv R = pt(r);
    iv t1 = divp(mul(pt(2.0), mul(R, isqrt(R))), pt(3.0));
    return fmin_(t1.hi, r);
}

static double pick_r_B(double Ya, double Yb, double bb, double ghi, double sig0)
{
    double a = 1e-6, b = 50.0, gr = 0.6180339887498949;
    for (int it = 0; it < 64; it++) {
        double r1 = b - gr * (b - a), r2 = a + gr * (b - a);
        double f1, f2;
        {
            double lam = r1 * fmin_(bb, Yb / sig0), g2 = 4.0 - bb - lam;
            double ih = fmin_((2.0 / 3.0) * r1 * sqrt_seed(r1), r1);
            double rho = ghi * sqrt_seed(1.0 + r1) / (2.0 * Ya * r1 * sqrt_seed(r1));
            f1 = (g2 <= 0.05 || rho >= 0.98) ? (1e10 + rho * 1e6 - g2 * 1e6)
                 : (Yb * ih / (2.0 * sqrt_seed(g2)) + 1.25 * rho);
        }
        {
            double lam = r2 * fmin_(bb, Yb / sig0), g2 = 4.0 - bb - lam;
            double ih = fmin_((2.0 / 3.0) * r2 * sqrt_seed(r2), r2);
            double rho = ghi * sqrt_seed(1.0 + r2) / (2.0 * Ya * r2 * sqrt_seed(r2));
            f2 = (g2 <= 0.05 || rho >= 0.98) ? (1e10 + rho * 1e6 - g2 * 1e6)
                 : (Yb * ih / (2.0 * sqrt_seed(g2)) + 1.25 * rho);
        }
        if (f1 < f2) b = r2; else a = r1;
    }
    return 0.5 * (a + b);
}

static double HB_minus_cell(double ba, double bb, double Ya, double Yb, double r, iv SIG0)
{
    iv R = pt(r);
    double lam_cap = fmin_(bb, divp(pt(Yb), SIG0).hi);
    iv lam = mul(R, pt(lam_cap));
    iv g2 = sub(sub(pt(4.0), pt(bb)), lam);
    if (!(g2.lo > 0.0)) { nfail++; return 1e300; }
    iv glo = isqrt(g2);
    iv ghi = isqrt(sub(pt(4.0), pt(ba)));
    iv t1 = divp(mul(pt(Yb), pt(ihat_minus_hi(r))), mul(pt(2.0), pt(glo.lo)));
    iv r32 = mul(R, isqrt(R));
    iv rho = divp(mul(pt(ghi.hi), isqrt(add(pt(1.0), R))),
                  mul(mul(pt(2.0), pt(Ya)), pt(r32.lo)));
    if (!(rho.hi < 1.0)) { nfail++; return 1e300; }
    return add(t1, mul(pt(1.25), rho)).hi;
}

static double HB_minus_weber(double ba, double bb, double Ybot, double c, iv SIG0)
{
    iv C = pt(c);
    iv lam = divp(C, SIG0);
    iv g2 = sub(sub(pt(4.0), pt(bb)), lam);
    if (!(g2.lo > 0.0)) { nfail++; return 1e300; }
    iv glo = isqrt(g2);
    iv ghi = isqrt(sub(pt(4.0), pt(ba)));
    iv t1 = divp(C, mul(pt(2.0), pt(glo.lo)));
    iv c32 = mul(C, isqrt(C));
    iv rho = divp(mul(pt(ghi.hi), isqrt(add(C, pt(Ybot)))),
                  mul(pt(2.0), pt(c32.lo)));
    if (!(rho.hi < 1.0)) { nfail++; return 1e300; }
    return add(t1, mul(pt(1.25), rho)).hi;
}

static double HB_minus_airy(double ba, double bb, double Ytop, double d)
{
    iv D = pt(d);
    iv q = divp(D, pt(Ytop));
    iv r = icbrt(mul(q, q));
    iv lam = mul(pt(bb), r);
    iv g2 = sub(sub(pt(4.0), pt(bb)), lam);
    if (!(g2.lo > 0.0)) { nfail++; return 1e300; }
    iv glo = isqrt(g2);
    iv ghi = isqrt(sub(pt(4.0), pt(ba)));
    iv t1 = divp(mul(pt(2.0), D), mul(pt(6.0), pt(glo.lo)));
    iv rho = divp(mul(pt(ghi.hi), isqrt(add(pt(1.0), pt(r.hi)))),
                  mul(pt(2.0), D));
    if (!(rho.hi < 1.0)) { nfail++; return 1e300; }
    return add(t1, mul(pt(1.25), rho)).hi;
}

static iv certify_E_ang_minus(void)
{
    /* Upgraded low-q window [0, Q1] with Q1 = 2.00:
     *   - b < 0: F - M <= sqrt(2 Q1)
     *   - 0 <= b < 2q: a0 <= 0 => M >= 1, F <= (8/pi) sqrt(Q1) => (8/pi)sqrt(Q1) - 1
     *   - 2q <= b < max(2q, 1+q): q < 1, b < 2 => Jensen F <= 2 sqrt(2), M >= 1 => 2 sqrt(2) - 1
     *   - max(2q, 1+q) <= b < 2q + 1: a0 <= 0, b1 <= 1-q, a1 <= 1+q => M >= 3, Jensen F <= 2 sqrt(2 Q1 + 1) => 2 sqrt(2 Q1 + 1) - 3
     *   - b >= 2q + 1: F - M <= 1 + 2(sqrt(b) - sqrt(b - 2q)) <= 1 + 4 Q1 / (sqrt(2 Q1 + 1) + 1). */
    const double Q1 = 2.00;
    iv SIG0 = isqrt(pt(Q1));
    iv FOUR_OVER_PI = divp(pt(4.0), PI);

    iv e1 = isqrt(mul(pt(2.0), pt(Q1)));
    iv e2 = sub(mul(divp(pt(8.0), PI), SIG0), pt(1.0));
    iv e3 = sub(mul(pt(2.0), SQRT2), pt(1.0));
    iv s2q1_p1 = isqrt(add(mul(pt(2.0), pt(Q1)), pt(1.0)));
    iv e4 = sub(mul(pt(2.0), s2q1_p1), pt(3.0));
    iv e5 = add(pt(1.0), divp(mul(pt(4.0), pt(Q1)), add(s2q1_p1, pt(1.0))));
    double emax = fmax_(fmax_(fmax_(e1.hi, e2.hi), fmax_(e3.hi, e4.hi)), e5.hi);

    /* Regime A: q >= Q1, alpha in (-2, 0] */
    {
        double E_triv = 3.65;
        iv gam_sig_min = mul(FOUR_OVER_PI, pt(E_triv));
        iv cA = pt(1.55);
        iv inv_gs = divp(pt(1.0), gam_sig_min);
        iv ratio = mul(cA, icbrt(mul(inv_gs, inv_gs)));
        if (!(ratio.hi < 1.0)) nfail++;
        iv cA32 = mul(cA, isqrt(cA));
        iv denom = mul(pt(3.0), isqrt(mul(pt(2.0), sub(pt(1.0), ratio))));
        iv t1 = divp(cA32, denom);
        iv rho = divp(pt(1.0), cA32);
        if (!(rho.hi < 1.0)) nfail++;
        iv t3 = divp(pt(1.0), mul(pt(6.0), cA32));
        iv HA = add(add(t1, rho), t3);
        iv EA = add(pt(2.0), mul(FOUR_OVER_PI, HA));
        emax = fmax_(emax, fmax_(E_triv, EA.hi));
    }

    /* Regime B: q >= Q1, alpha in [0, 2) */
    {
        const int NS = 128;
        const double Ybot = 0.08, Ytop = 24.0;
        double hB_max = 0.0;
        for (int s = 0; s < NS; s++) {
            double ba = (2.0 * s) / (double)NS;
            double bb = (2.0 * (s + 1)) / (double)NS;
            double ghi_d = sqrt_hi(4.0 - ba);
            double hw = HB_minus_weber(ba, bb, Ybot, 1.32, SIG0);
            double ha = HB_minus_airy(ba, bb, Ytop, 1.45);
            if (hw > hB_max) hB_max = hw;
            if (ha > hB_max) hB_max = ha;
            double Ya = Ybot;
            while (Ya < Ytop) {
                double Yb = up1(Ya * 1.02);
                if (Yb > Ytop) Yb = Ytop;
                double r = pick_r_B(Ya, Yb, bb, ghi_d, SIG0.lo);
                double hc = HB_minus_cell(ba, bb, Ya, Yb, r, SIG0);
                if (hc > hB_max) hB_max = hc;
                Ya = Yb;
            }
        }
        iv EB = add(pt(2.0), mul(FOUR_OVER_PI, pt(hB_max)));
        emax = fmax_(emax, EB.hi);
    }

    /* Regime R: q >= Q1, alpha >= 2 (kap = 1.50 gives ~4.10) */
    {
        iv kap = pt(1.50);
        iv lam_max = divp(kap, SIG0);
        iv g2 = sub(pt(4.0), lam_max);
        if (!(g2.lo > 0.0)) nfail++;
        iv t1 = divp(kap, isqrt(g2));
        iv rho = divp(pt(1.0), kap);
        if (!(rho.hi < 1.0)) nfail++;
        iv t3 = divp(pt(1.0), mul(pt(4.0), kap));
        iv HR = add(add(t1, rho), t3);
        iv ER = add(pt(2.0), mul(FOUR_OVER_PI, HR));
        emax = fmax_(emax, ER.hi);
    }

    return pt(up1(emax));
}

/* Quadrature tables:
 *   NQUAD = 512 for once-per-cell elliptic integrals,
 *   NQ_FAST = 128 for inside-bridge F(b, q) lower bounds! */
#define NQUAD 512
#define NQ_FAST 128
static iv SIN2_CELL[NQUAD], COS2_CELL[NQUAD], QUAD_W;
static iv COS2_FAST[NQ_FAST], QW_FAST;

static void init_core(void)
{
    uint64_t inf_bits = 0x7ff0000000000000ULL;
    memcpy(&INF_POS, &inf_bits, 8);

    PI = mk(dn1(3.1415926535897931), up1(3.1415926535897936));
    /* Self-check PI via sin(pi/6) = 0.5 */
    {
        iv s6_lo = esin(divp(pt(PI.lo), pt(6.0)).lo);
        iv s6_hi = esin(divp(pt(PI.hi), pt(6.0)).hi);
        if (!(s6_lo.lo <= 0.5 && s6_hi.hi >= 0.5)) nfail++;
    }
    SQRT2 = isqrt(pt(2.0));
    C_PLUS = sub(pt(1.0), mul(pt(0.25), PI));
    if (!(C_PLUS.lo > 0.21460183)) nfail++;

    QUAD_W = divp(mul(pt(2.0), PI), pt((double)NQUAD));
    for (int j = 0; j < NQUAD; j++) {
        double a_lo = divp(mul(pt((double)j), PI), pt(2.0 * (double)NQUAD)).lo;
        double a_hi = divp(mul(pt((double)(j + 1)), PI), pt(2.0 * (double)NQUAD)).hi;
        if (a_lo < 0.0) a_lo = 0.0;
        double s_lo = esin(a_lo).lo;
        if (s_lo < 0.0) s_lo = 0.0;
        double s_hi = (a_hi >= 1.5707963) ? 1.0 : fmin_(1.0, esin(a_hi).hi);
        SIN2_CELL[j] = mk(dn1(s_lo * s_lo), up1(s_hi * s_hi));
        COS2_CELL[j] = sub(pt(1.0), mul(pt(2.0), SIN2_CELL[j]));
    }

    QW_FAST = divp(mul(pt(2.0), PI), pt((double)NQ_FAST));
    for (int j = 0; j < NQ_FAST; j++) {
        double a_lo = divp(mul(pt((double)j), PI), pt(2.0 * (double)NQ_FAST)).lo;
        double a_hi = divp(mul(pt((double)(j + 1)), PI), pt(2.0 * (double)NQ_FAST)).hi;
        if (a_lo < 0.0) a_lo = 0.0;
        double s_lo = esin(a_lo).lo;
        if (s_lo < 0.0) s_lo = 0.0;
        double s_hi = (a_hi >= 1.5707963) ? 1.0 : fmin_(1.0, esin(a_hi).hi);
        iv s2 = mk(dn1(s_lo * s_lo), up1(s_hi * s_hi));
        COS2_FAST[j] = sub(pt(1.0), mul(pt(2.0), s2));
    }

    {
        iv pi2 = mul(pt(0.5), PI);
        COS_Q_STEP = divp(pi2, pt((double)NCOS_Q));
        COS_Q_INV_STEP = divp(pt((double)NCOS_Q), pi2);
        COS_Q_TAB[0] = pt(1.0);
        for (int k = 1; k < NCOS_Q; k++) {
            COS_Q_TAB[k] = ecos_pos_iv(mul(pt((double)k), COS_Q_STEP));
        }
        COS_Q_TAB[NCOS_Q] = pt(0.0);
    }
    E_ANG = certify_E_ang_minus();
    certify_vaaler_p3();
}

/* Outward-rounded Cauchy-interlacing Tridiagonal Mathieu Sturm lower bound on M(b_lo, q) for all q in q_iv */
static long mathieu_sturm_iv_lo(double b_lo, iv q_iv)
{
    if (b_lo < -2.0 * q_iv.hi) return 0;
    int L = (int)sqrt_hi(fmax_(0.0, b_lo + 2.0 * q_iv.hi)) + (int)(2.0 * sqrt_hi(q_iv.hi)) + 16;
    if (L > 320) L = 320;
    iv q2 = mul(q_iv, q_iv);
    iv B = pt(b_lo);
    long tot = 0;
    for (int fam = 0; fam < 4; fam++) {
        long cnt = 0;
        int have_prev = 0;
        iv d = pt(0.0);
        for (int i = 0; i < L; i++) {
            double r = (fam == 0) ? (2.0 * (double)i) :
                       (fam == 3) ? (2.0 * (double)(i + 1)) : (2.0 * (double)i + 1.0);
            iv Di = sub(pt(r * r), B);
            if (i == 0 && fam == 1) Di = add(Di, q_iv);
            else if (i == 0 && fam == 2) Di = sub(Di, q_iv);

            if (!have_prev) {
                d = Di;
                have_prev = 1;
            } else {
                iv e2 = (fam == 0 && i == 1) ? mul(pt(2.0), q2) : q2;
                if (d.hi < 0.0 || d.lo > 0.0) {
                    d = sub(Di, div_nz(e2, d));
                } else {
                    /* 0 in d: delete row/column i by Cauchy interlacing! */
                    have_prev = 0;
                    continue;
                }
            }
            if (d.hi < 0.0) cnt++;
        }
        tot += cnt;
    }
    return tot;
}

/* Certified lower bound on F(0.5 * kap^2 * beta, 0.25 * eps * kap^2) / kap across eps in eps_box */
static double F_over_kap_lo(double beta, iv eps_box)
{
    iv B = pt(beta);
    double sum_lo = 0.0;
    for (int j = 0; j < NQ_FAST; j++) {
        iv arg = sub(B, mul(eps_box, COS2_FAST[j]));
        if (arg.lo > 0.0) sum_lo = dn1(sum_lo + sqrt_lo(arg.lo));
    }
    iv denom = mul(PI, SQRT2);
    return divp(mul(pt(QW_FAST.lo), pt(sum_lo)), denom).lo;
}

/* ==========================================================================
 * Exact K x K Cosine (N,N) and Sine-Cosine (D,N) Radial Rayleigh-Ritz +
 * Outward-Rounded Cauchy-Interlacing Interval LDL^T Sylvester Inertia!
 * ========================================================================== */
#define K_RR 28

typedef struct {
    int is_dn; /* 0 = (N,N) cosine basis on [0, ha]; 1 = (D,N) sin((r+1/2)pi u) basis on [0, ha] */
    double ha;
    iv B0[K_RR][K_RR];   /* interval enclosure of potential matrix B0 */
    double B0_mid[K_RR][K_RR]; /* plain-double midpoint for fast candidate search */
} rr_mat_t;

static void swap_iv_rc_n(iv A[K_RR][K_RR], int p, int q, int N_sub)
{
    if (p == q) return;
    for (int k = 0; k < N_sub; k++) { iv t = A[p][k]; A[p][k] = A[q][k]; A[q][k] = t; }
    for (int k = 0; k < N_sub; k++) { iv t = A[k][p]; A[k][p] = A[k][q]; A[k][q] = t; }
}

static int rr_cert_neg_pivots_n(const rr_mat_t *rr, double beta, double kap_a, int N_sub)
{
    iv A[K_RR][K_RR];
    iv K = pt(kap_a), HA = pt(rr->ha);
    iv c_kin = divp(mul(pt(2.0), mul(PI, PI)), mul(mul(K, K), mul(HA, HA)));
    iv BETA = pt(beta);
    for (int r = 0; r < N_sub; r++) {
        for (int s = 0; s < N_sub; s++) A[r][s] = mk(-rr->B0[r][s].hi, -rr->B0[r][s].lo);
        double rk = rr->is_dn ? ((double)r + 0.5) : (double)r;
        A[r][r] = add(A[r][r], add(BETA, mul(pt(rk * rk), c_kin)));
    }
    int neg = 0, j = 0;
    while (j < N_sub) {
        int best_p = -1;
        double max_diag = 0.0;
        for (int p = j; p < N_sub; p++) {
            iv d = A[p][p];
            if (d.hi < 0.0 || d.lo > 0.0) {
                double m = fmin_(fabs_(d.lo), fabs_(d.hi));
                if (m > max_diag) { max_diag = m; best_p = p; }
            }
        }
        int off_r = -1, off_s = -1;
        double max_off = 0.0;
        for (int r = j; r < N_sub; r++) {
            for (int s = r + 1; s < N_sub; s++) {
                double m = fmax_(fabs_(A[r][s].lo), fabs_(A[r][s].hi));
                if (m > max_off) { max_off = m; off_r = r; off_s = s; }
            }
        }
        if (best_p >= 0 && max_diag >= 0.525 * max_off) {
            swap_iv_rc_n(A, j, best_p, N_sub);
            iv dj = A[j][j];
            if (dj.hi < 0.0) neg++;
            for (int i = j + 1; i < N_sub; i++) {
                iv lij = div_nz(A[i][j], dj);
                for (int k = i; k < N_sub; k++) {
                    A[k][i] = sub(A[k][i], mul(lij, A[k][j]));
                    A[i][k] = A[k][i];
                }
            }
            j++;
        } else if (off_r >= 0 && j + 1 < N_sub) {
            iv a0 = A[off_r][off_r], b0 = A[off_r][off_s], c0 = A[off_s][off_s];
            iv det0 = sub(mul(a0, c0), mul(b0, b0));
            if (det0.hi < 0.0) {
                swap_iv_rc_n(A, j, off_r, N_sub);
                int s_now = (off_s == j) ? off_r : off_s;
                swap_iv_rc_n(A, j + 1, s_now, N_sub);
                iv a = A[j][j], b = A[j][j + 1], c = A[j + 1][j + 1];
                iv det = sub(mul(a, c), mul(b, b));
                if (det.hi < 0.0) {
                    neg++;
                    iv W0[K_RR], W1[K_RR];
                    for (int k = j + 2; k < N_sub; k++) {
                        W0[k] = div_nz(sub(mul(c, A[j][k]), mul(b, A[j + 1][k])), det);
                        W1[k] = div_nz(sub(mul(a, A[j + 1][k]), mul(b, A[j][k])), det);
                    }
                    for (int i = j + 2; i < N_sub; i++) {
                        for (int k = i; k < N_sub; k++) {
                            iv upd = add(mul(A[j][i], W0[k]), mul(A[j + 1][i], W1[k]));
                            A[k][i] = sub(A[k][i], upd);
                            A[i][k] = A[k][i];
                        }
                    }
                    j += 2;
                    continue;
                }
            }
            if (best_p >= 0) {
                swap_iv_rc_n(A, j, best_p, N_sub);
                iv dj = A[j][j];
                if (dj.hi < 0.0) neg++;
                for (int i = j + 1; i < N_sub; i++) {
                    iv lij = div_nz(A[i][j], dj);
                    for (int k = i; k < N_sub; k++) {
                        A[k][i] = sub(A[k][i], mul(lij, A[k][j]));
                        A[i][k] = A[k][i];
                    }
                }
            }
            j++;
        } else {
            j++;
        }
    }
    return neg;
}

/* Zero-libm cyclic Jacobi symmetric eigenvalue proposer (plain double, N <= 32).
 * ONLY proposes candidate eigenvalues; 100% of mathematical certification is performed
 * by outward-rounded interval Bunch-Kaufman LDL^T (rr_cert_neg_pivots / polar_rr_cert_neg). */
static void jacobi_sym_eigs_desc(int N, double M[32][32], double eig[32])
{
    for (int sw = 0; sw < 8; sw++) {
        int moved = 0;
        for (int p = 0; p < N - 1; p++) {
            for (int q = p + 1; q < N; q++) {
                double apq = M[p][q];
                double sc = fabs_(M[p][p]) + fabs_(M[q][q]) + 1e-18;
                if (fabs_(apq) <= 1e-13 * sc) continue;
                moved = 1;
                double tau = (M[q][q] - M[p][p]) / (2.0 * apq);
                double rt = sqrt_seed(1.0 + tau * tau);
                double t = (tau >= 0.0) ? (1.0 / (tau + rt)) : (-1.0 / (-tau + rt));
                double c = 1.0 / sqrt_seed(1.0 + t * t);
                double s = t * c;
                M[p][p] -= t * apq;
                M[q][q] += t * apq;
                M[p][q] = 0.0;
                M[q][p] = 0.0;
                for (int k = 0; k < p; k++) {
                    double kp = M[k][p], kq = M[k][q];
                    M[k][p] = c * kp - s * kq;
                    M[k][q] = s * kp + c * kq;
                }
                for (int k = p + 1; k < q; k++) {
                    double pk = M[p][k], kq = M[k][q];
                    M[p][k] = c * pk - s * kq;
                    M[k][q] = s * pk + c * kq;
                }
                for (int k = q + 1; k < N; k++) {
                    double pk = M[p][k], qk = M[q][k];
                    M[p][k] = c * pk - s * qk;
                    M[q][k] = s * pk + c * qk;
                }
            }
        }
        if (!moved) break;
    }
    for (int i = 0; i < N; i++) eig[i] = M[i][i];
    for (int i = 1; i < N; i++) {
        double v = eig[i];
        int j = i - 1;
        while (j >= 0 && eig[j] < v) { eig[j + 1] = eig[j]; j--; }
        eig[j + 1] = v;
    }
}

static int rr_certified_thresholds_cap(const rr_mat_t *rr, double kap_a, double beta_min, double beta_top, int max_n, double out_beta[K_RR])
{
    double M[32][32], eig[32];
    double pi_d = 3.14159265358979323846;
    double c_kin = (2.0 * pi_d * pi_d) / (kap_a * kap_a * rr->ha * rr->ha);
    (void)beta_top;
    if (max_n > K_RR) max_n = K_RR;
    int N_jac = (max_n + 6 < K_RR) ? (max_n + 6) : K_RR;
    for (int r = 0; r < N_jac; r++) {
        for (int s = 0; s < N_jac; s++) M[r][s] = rr->B0_mid[r][s];
        double rk = rr->is_dn ? ((double)r + 0.5) : (double)r;
        M[r][r] -= (rk * rk) * c_kin;
    }
    jacobi_sym_eigs_desc(N_jac, M, eig);

    int count = 0;
    for (int n = 0; n < max_n; n++) {
        if (eig[n] < beta_min - 1e-4 * (1.0 + fabs_(beta_min))) break;
        int N_sub = (n + 6 < N_jac) ? (n + 6) : N_jac;
        double cand = eig[n] - 1e-7 * (1.0 + fabs_(eig[n]));
        if (cand < beta_min) cand = beta_min;
        int ok = 0;
        if (rr_cert_neg_pivots_n(rr, cand, kap_a, N_sub) >= n + 1) {
            ok = 1;
        } else {
            for (int tr = 0; tr < 8; tr++) {
                if (rr_cert_neg_pivots_n(rr, cand, kap_a, N_jac) >= n + 1) { ok = 1; break; }
                cand -= (1e-5 * (double)(1 << tr)) * (1.0 + fabs_(cand));
                if (cand < beta_min) {
                    if (rr_cert_neg_pivots_n(rr, beta_min, kap_a, N_jac) >= n + 1) { cand = beta_min; ok = 1; }
                    break;
                }
            }
        }
        if (!ok) break;
        out_beta[count++] = cand;
    }
    return count;
}

/* ==========================================================================
 * 2nd-Order Certified Radial Action Lower Bound psi(0.5*kap^2*beta)/kap
 * via exact S(U) = U^2 - 4*beta*U + 4*eps^2 Convex-Midpoint / Concave-Trapezoid!
 * ========================================================================== */
/* Outward-rounded x / tanh(x) = x * coth(x) upper bound for x >= 0 */
static double xcoth_hi(double x)
{
    if (x <= 1e-7) return up1(1.0 + x * x);
    /* For small x <= 0.05, x*coth(x) <= 1 + x^2/3 + x^4/45 <= 1 + 0.34*x^2 avoids 0/0 cancellation! */
    if (x <= 0.05) {
        iv X2 = mul(pt(x), pt(x));
        return add(pt(1.0), mul(pt(0.35), X2)).hi;
    }
    iv e2x = eexp(up1(2.0 * x));
    iv coth_x = divp(add(e2x, pt(1.0)), sub(e2x, pt(1.0)));
    return mul(pt(x), coth_x).hi;
}

static double coth_hi(double y)
{
    /* Upper bound on coth(y) for y > 0 */
    if (y <= 0.02) {
        /* coth(y) = (1/y) * (y*coth(y)) <= (1 + 0.35*y^2) / y */
        return divp(pt(xcoth_hi(y)), pt(y)).hi;
    }
    iv e2y = eexp(dn1(2.0 * y));
    return divp(add(e2y, pt(1.0)), sub(e2y, pt(1.0))).hi;
}

/* Certified tau_band upper bound on cell [ma, mb] x [ha, hb] at kap >= kap_lo.
 * Note: kap_at_mu0_lo is a certified lower bound on k * exp(mu0) for all b > B_bulk! */
static double tau_band_cert_hi(double ma, double dmax_cap, double kap_mu0_lo, int dec_flag)
{
    double best = 1e300;
    double coth2a = (ma > 0.0) ? coth_hi(2.0 * ma) : 0.0;
    for (int m = 5; m <= 300; m += 4) {
        double tc = 0.01 * (double)m;
        iv d_kap = isqrt(divp(mul(PI, pt(tc)), pt(kap_mu0_lo)));
        double dmax = fmin_(dmax_cap, d_kap.hi);
        double xc = xcoth_hi(dmax);
        double xc2 = (ma > 0.0) ? fmin_(xc, up1(dmax * coth2a)) : xc;
        iv K = mul(pt(0.25), pt(up1(xc + xc2)));
        iv rho = divp(K, mul(PI, pt(tc)));
        if (!(rho.hi < 0.98)) continue;
        iv factor = pt(dec_flag ? 0.5 : 1.5);
        iv tb = add(pt(tc), divp(mul(factor, rho), PI));
        if (tb.hi < best) best = tb.hi;
    }
    if (!(best < 1e200)) return 1e9;
    return best;
}

/* Certified Riccati turning-point loss L_tp < 0.5 (so c_tp = 0.5 - L_tp > 0!)
 * for b with mu0 >= mu_ref > 0 and k * exp(mu0) >= kap_ref_lo!
 * A0 <= 1.38 ensures M(mu) > 0 and M'(mu_a) < 0 in BOTH mu0 > mu1 and mu0 <= mu1 < mu_a! */
static int tau_tp_riccati_cert_hi(double mu_ref, double dmax_cap, double kap_ref_lo, double *loss_hi_out)
{
    if (!(mu_ref > 0.0 && kap_ref_lo > 0.0)) return 0;
    double best = 1e300;
    double coth2r = coth_hi(2.0 * mu_ref);
    for (int m = 66; m <= 138; m += 3) {
        double a0_d = 0.01 * (double)m;
        iv A0 = pt(a0_d);
        iv A02 = mul(A0, A0);
        if (!(A02.hi < 1.98)) continue;
        iv tc = divp(A0, PI);
        iv d_kap = isqrt(divp(A0, pt(kap_ref_lo)));
        double dmax = fmin_(dmax_cap, d_kap.hi);

        /* Upper bound on 1/chi = (sinh(d)/d) * (cosh(d) + coth(2*mu0)*sinh(d)) at d = dmax */
        iv inv_chi;
        if (dmax <= 1e-6) {
            inv_chi = pt(up1(1.0 + 2.0 * dmax * (1.0 + coth2r)));
        } else {
            iv ed = eexp(dmax), emd = divp(pt(1.0), ed);
            iv sh_d = mul(pt(0.5), sub(ed, emd));
            iv ch_d = mul(pt(0.5), add(ed, emd));
            iv sh_over_d = (dmax <= 0.05) ? add(pt(1.0), mul(pt(0.20), mul(pt(dmax), pt(dmax))))
                                          : divp(sh_d, pt(dmax));
            inv_chi = mul(sh_over_d, add(ch_d, mul(pt(coth2r), sh_d)));
        }
        iv chi_lo = pt(divp(pt(1.0), pt(inv_chi.hi)).lo);

        /* Verify M'(mu_a) <= 0 condition in outward-rounded interval arithmetic:
         * 0.8 * [1 - chi_lo * A0^2 * (1/3 - A0^2/72)]_+ <= chi_lo^{2/3} * A0^{4/3} * (1/2 - A0^2/30) */
        iv c13 = sub(divp(pt(1.0), pt(3.0)), divp(A02, pt(72.0)));
        if (!(c13.lo > 0.0)) continue;
        iv br_l = sub(pt(1.0), mul(chi_lo, mul(A02, pt(c13.lo))));
        double lhs_hi = (br_l.hi <= 0.0) ? 0.0 : mul(pt(0.8), pt(br_l.hi)).hi;

        iv chi13 = icbrt(chi_lo);
        iv chi23 = mul(pt(chi13.lo), pt(chi13.lo));
        iv a0_13 = icbrt(A0);
        iv a0_43 = mul(A0, pt(a0_13.lo));
        iv c12 = sub(pt(0.5), divp(A02, pt(30.0)));
        if (!(c12.lo > 0.0)) continue;
        double rhs_lo = mul(mul(pt(chi23.lo), pt(a0_43.lo)), pt(c12.lo)).lo;
        if (!(lhs_hi <= rhs_lo)) continue;

        double xc = xcoth_hi(dmax);
        double xc2 = fmin_(xc, up1(dmax * coth2r));
        iv rho = divp(mul(pt(0.25), pt(up1(xc + xc2))), A0);
        if (!(rho.hi < 0.98)) continue;

        /* R_sh = cosh(2*dmax) + coth(2*mu_ref)*sinh(2*dmax) */
        iv e2d = eexp(up1(2.0 * dmax)), em2d = divp(pt(1.0), e2d);
        iv ch2d = mul(pt(0.5), add(e2d, em2d));
        iv sh2d = mul(pt(0.5), sub(e2d, em2d));
        iv R_sh = add(ch2d, mul(pt(coth2r), sh2d));
        iv inv_R2 = divp(pt(1.0), mul(pt(R_sh.hi), pt(R_sh.hi)));
        iv frac_arg = sub(pt(1.0), pt(inv_R2.lo));
        if (frac_arg.hi < 0.0) frac_arg = pt(0.0);
        iv frac_sh = isqrt(pt(frac_arg.hi));

        iv w2_br = add(divp(pt(2.0), pt(3.0)), mul(pt(2.0), frac_sh));
        iv w2_int = mul(divp(rho, mul(pt(4.0), PI)), w2_br);
        iv loss = add(add(divp(mul(pt(2.0), tc), pt(3.0)), divp(rho, PI)), w2_int);
        if (loss.hi < best) best = loss.hi;
    }
    if (best < 0.5) {
        *loss_hi_out = best;
        return 1;
    }
    return 0;
}





/* ==========================================================================
 * STAGE 4 UPGRADE 1: Self-Certified Airy First-Zero Turning-Point Lemma
 *   Certifies R(0) <= 0.730, x0' <= 1.025, xz <= 2.345, xmin >= 1.984*chi^{1/3}
 *   via 20-term outward-rounded power series; starts Prufer at theta(mu_z)=pi/2
 *   so cos^2(pi/2)=0 eliminates the entire -rho/pi first-order loss!
 * ========================================================================== */
static void airy_osc_eval(double x, double y0, double yp0, iv *y_out, iv *yp_out)
{
    iv X = pt(x), X3 = mul(X, mul(X, X));
    iv p0 = pt(y0), p1 = mul(pt(yp0), X);
    iv sum = add(p0, p1);
    iv dsum = pt(yp0);
    double rem_y = 0.0, rem_yp = 0.0;
    for (int k = 1; k <= 18; k++) {
        double d0 = (double)(3 * k) * (double)(3 * k - 1);
        double d1 = (double)(3 * k + 1) * (double)(3 * k);
        p0 = divp(mul(mk(-p0.hi, -p0.lo), X3), pt(d0));
        p1 = divp(mul(mk(-p1.hi, -p1.lo), X3), pt(d1));
        sum = add(sum, add(p0, p1));
        if (x > 0.0) {
            dsum = add(dsum, add(divp(mul(pt((double)(3 * k)), p0), X),
                                 divp(mul(pt((double)(3 * k + 1)), p1), X)));
        }
        if (k == 18) {
            rem_y = up1(fmax_(fabs_(p0.lo), fabs_(p0.hi)) + fmax_(fabs_(p1.lo), fabs_(p1.hi)));
            rem_yp = (x > 0.0) ? up1(divp(pt(up1(60.0 * rem_y)), X).hi) : 0.0;
        }
    }
    *y_out  = mk(dn1(sum.lo - rem_y), up1(sum.hi + rem_y));
    *yp_out = mk(dn1(dsum.lo - rem_yp), up1(dsum.hi + rem_yp));
}

static void airy_decay_eval(double t, double u0, double up0, iv *u_out, iv *up_out)
{
    iv T = pt(t), T3 = mul(T, mul(T, T));
    iv p0 = pt(u0), p1 = mul(pt(up0), T);
    iv sum = add(p0, p1);
    iv dsum = pt(up0);
    double rem_u = 0.0, rem_up = 0.0;
    for (int k = 1; k <= 20; k++) {
        double d0 = (double)(3 * k) * (double)(3 * k - 1);
        double d1 = (double)(3 * k + 1) * (double)(3 * k);
        p0 = divp(mul(p0, T3), pt(d0));
        p1 = divp(mul(p1, T3), pt(d1));
        sum = add(sum, add(p0, p1));
        if (t > 0.0) {
            dsum = add(dsum, add(divp(mul(pt((double)(3 * k)), p0), T),
                                 divp(mul(pt((double)(3 * k + 1)), p1), T)));
        }
        if (k == 20) {
            double r = up1(2.0 * (fmax_(fabs_(p0.lo), fabs_(p0.hi)) + fmax_(fabs_(p1.lo), fabs_(p1.hi))));
            rem_u = r;
            rem_up = (t > 0.0) ? up1(divp(pt(up1(70.0 * r)), T).hi) : 0.0;
        }
    }
    *u_out  = mk(dn1(sum.lo - rem_u), up1(sum.hi + rem_u));
    *up_out = mk(dn1(dsum.lo - rem_up), up1(dsum.hi + rem_up));
}

static int certify_airy_zero_constants(void)
{
    /* Verify barrier constant c = 0.63 satisfies c^{3/2} >= 0.5 */
    if (!(mul(pt(0.63), isqrt(pt(0.63))).lo >= 0.5)) return 0;
    /* Verify u(2.40) > 0, u'(2.40) < 0, and -u'(2.40)/u(2.40) > sqrt(2.40 + 0.63) */
    iv u, up;
    airy_decay_eval(2.40, 1.0, -0.730, &u, &up);
    iv B_T = isqrt(add(pt(2.40), pt(0.63)));
    if (!(u.lo > 0.0 && up.hi < 0.0)) return 0;
    if (!(divp(mk(-up.hi, -up.lo), u).lo > B_T.hi)) return 0;
    /* Verify y_+'(1.025) < 0, y_+(1.025) > 0, and y_+(2.345) < 0 */
    iv y1, yp1, y2, yp2;
    airy_osc_eval(1.025, 1.0, 0.730, &y1, &yp1);
    airy_osc_eval(2.345, 1.0, 0.730, &y2, &yp2);
    if (!(y1.lo > 0.0 && yp1.hi < 0.0 && y2.hi < 0.0)) return 0;
    /* Verify Y0(x) > 0 on [0, 1.984] */
    for (int k = 1; k <= 16; k++) {
        iv yk, ypk;
        airy_osc_eval((1.984 * (double)k) / 16.0, 1.0, 0.0, &yk, &ypk);
        if (!(yk.lo > 0.0)) return 0;
    }
    return 1;
}

static int tau_tp_zero_cert_hi(double mu_ref, double dmax_cap, double kap_ref_lo, double *loss_hi_out)
{
    if (!(mu_ref > 0.0 && kap_ref_lo > 0.0)) return 0;
    iv em4r = eexp(-dn1(4.0 * mu_ref));
    iv sh2_norm = mul(pt(0.5), sub(pt(1.0), em4r));
    if (!(sh2_norm.lo > 0.0)) return 0;
    iv alpha_lo_iv = icbrt(mul(mul(pt(kap_ref_lo), pt(kap_ref_lo)), pt(sh2_norm.lo)));
    if (!(alpha_lo_iv.lo > 0.0)) return 0;

    double x_max = 2.345, x_min_base = 1.984, x0p = 1.025;
    double d_z = divp(pt(x_max), pt(alpha_lo_iv.lo)).hi;
    if (d_z > dmax_cap) d_z = dmax_cap;

    double coth2r = coth_hi(2.0 * mu_ref);
    iv inv_chi;
    if (d_z <= 1e-6) {
        inv_chi = pt(up1(1.0 + 2.0 * d_z * (1.0 + coth2r)));
    } else {
        iv ed = eexp(d_z), emd = divp(pt(1.0), ed);
        iv sh_d = mul(pt(0.5), sub(ed, emd));
        iv ch_d = mul(pt(0.5), add(ed, emd));
        iv sh_over_d = (d_z <= 0.05) ? add(pt(1.0), mul(pt(0.20), mul(pt(d_z), pt(d_z))))
                                     : divp(sh_d, pt(d_z));
        inv_chi = mul(sh_over_d, add(ch_d, mul(pt(coth2r), sh_d)));
    }
    iv chi_lo = pt(divp(pt(1.0), pt(inv_chi.hi)).lo);
    iv sq_inv_chi = isqrt(pt(inv_chi.hi));

    iv xm32 = mul(pt(x_max), isqrt(pt(x_max)));
    iv act_z_hi = divp(mul(pt(sq_inv_chi.hi), mul(divp(pt(2.0), pt(3.0)), pt(xm32.hi))), PI);
    iv term1 = sub(pt(act_z_hi.hi), pt(0.5));

    iv x0p32 = mul(pt(x0p), isqrt(pt(x0p)));
    iv act_0p_hi = divp(mul(pt(sq_inv_chi.hi), mul(divp(pt(2.0), pt(3.0)), pt(x0p32.hi))), PI);

    iv e2d = eexp(up1(2.0 * d_z)), em2d = divp(pt(1.0), e2d);
    iv ch2d = mul(pt(0.5), add(e2d, em2d));
    iv sh2d = mul(pt(0.5), sub(e2d, em2d));
    iv R_sh = add(ch2d, mul(pt(coth2r), sh2d));
    iv xmin32 = mul(pt(x_min_base), isqrt(pt(x_min_base)));
    iv w_z = divp(pt(R_sh.hi), mul(pt(4.0), mul(pt(xmin32.lo), isqrt(pt(chi_lo.lo)))));
    if (!(w_z.hi < 0.98)) return 0;

    iv term2 = divp(pt(w_z.hi), mul(pt(2.0), PI));
    double loss = up1(term1.hi + term2.hi);
    if (act_0p_hi.hi > loss) loss = act_0p_hi.hi;
    if (loss < 0.5) {
        *loss_hi_out = loss;
        return 1;
    }
    return 0;
}

static int tau_tp_best_cert_hi(double mu_ref, double dmax_cap, double kap_ref_lo, double *loss_hi_out)
{
    double l1 = 1e9, l2 = 1e9;
    int o1 = tau_tp_riccati_cert_hi(mu_ref, dmax_cap, kap_ref_lo, &l1);
    int o2 = tau_tp_zero_cert_hi(mu_ref, dmax_cap, kap_ref_lo, &l2);
    if (!o1 && !o2) return 0;
    *loss_hi_out = (o1 && (!o2 || l1 < l2)) ? l1 : l2;
    return 1;
}

/* ==========================================================================
 * STAGE 4 UPGRADE 3: Self-Certified General Vaaler Degree N in {3, 7, 15}
 * ========================================================================== */
#define V_MAXN 15
typedef struct {
    int N;
    double c[V_MAXN], d[V_MAXN], amp[V_MAXN];
    double two_CN_hi;
    double sum_jc_hi;
    double two_qmax_hi;
} vaaler_deg_t;
static vaaler_deg_t V_DEGS[5];

static void init_vaaler_deg(vaaler_deg_t *v, int N)
{
    v->N = N;
    iv NP1 = pt((double)(N + 1));
    double sjc = 0.0, qm = 0.0;
    for (int j = 1; j <= N; j++) {
        iv t = divp(pt((double)j), NP1);
        iv th = mul(PI, t);
        iv s, c;
        if (2 * j <= N + 1) {
            s = esin_pos_iv(th);
            c = ecos_pos_iv(th);
        } else {
            iv th2 = sub(PI, th);
            s = esin_pos_iv(th2);
            iv c2 = ecos_pos_iv(th2);
            c = mk(-c2.hi, -c2.lo);
        }
        iv cot_t = divp(c, s);
        iv J = add(mul(th, mul(sub(pt(1.0), t), cot_t)), t);
        iv cj = divp(J, mul(PI, pt((double)j)));
        iv dj = divp(sub(pt(1.0), t), NP1);
        v->c[j - 1] = 0.5 * (cj.lo + cj.hi);
        v->d[j - 1] = 0.5 * (dj.lo + dj.hi);
        iv amp = isqrt(add(mul(pt(v->c[j - 1]), pt(v->c[j - 1])), mul(pt(v->d[j - 1]), pt(v->d[j - 1]))));
        v->amp[j - 1] = amp.hi;
        sjc = up1(sjc + up1((double)j * amp.hi));
        qm = up1(qm + up1(2.0 * amp.hi));
    }
    v->sum_jc_hi = sjc;
    v->two_qmax_hi = qm;
    const int M = 4096;
    iv INV_M = divp(pt(1.0), pt((double)M));
    double cmax = 0.0;
    iv two_pi = mul(pt(2.0), PI);
    for (int k = 0; k < M; k++) {
        iv X = mk(mul(pt((double)k), INV_M).lo, mul(pt((double)(k + 1)), INV_M).hi);
        iv saw = sub(X, pt(0.5));
        iv Q = pt(0.0);
        for (int j = 1; j <= N; j++) {
            iv ang = mul(mul(pt(2.0 * (double)j), PI), X);
            int qn = (int)(ang.lo / two_pi.hi);
            iv a = sub(ang, mul(pt((double)qn), two_pi));
            if (a.lo < 0.0) a = add(a, two_pi);
            double a0 = a.lo, a1 = a.hi;
            double slo = 1.0, shi = -1.0, clo = 1.0, chi = -1.0;
            double pts[10]; pts[0] = a0; pts[1] = a1; int np = 2;
            double qv[4] = {0.5 * PI.lo, PI.lo, 1.5 * PI.lo, 2.0 * PI.lo};
            for (int r = 0; r < 4; r++) {
                if (qv[r] > a0 && qv[r] < a1) pts[np++] = qv[r];
                if (qv[r] + two_pi.lo > a0 && qv[r] + two_pi.lo < a1) pts[np++] = qv[r] + two_pi.lo;
            }
            for (int ip = 0; ip < np; ip++) {
                double th = pts[ip];
                while (th >= two_pi.hi) th -= two_pi.lo;
                while (th < 0.0) th += two_pi.lo;
                iv sv, cv;
                if (th <= 0.5 * PI.hi) { sv = esin_pos_iv(pt(th)); cv = ecos_pos_iv(pt(th)); }
                else if (th <= PI.hi) { iv t2 = sub(PI, pt(th)); if (t2.lo < 0) t2.lo = 0; sv = esin_pos_iv(t2); cv = ecos_pos_iv(t2); cv = mk(-cv.hi, -cv.lo); }
                else if (th <= 1.5 * PI.hi) { iv t2 = sub(pt(th), PI); if (t2.lo < 0) t2.lo = 0; sv = esin_pos_iv(t2); sv = mk(-sv.hi, -sv.lo); cv = ecos_pos_iv(t2); cv = mk(-cv.hi, -cv.lo); }
                else { iv t2 = sub(two_pi, pt(th)); if (t2.lo < 0) t2.lo = 0; sv = esin_pos_iv(t2); sv = mk(-sv.hi, -sv.lo); cv = ecos_pos_iv(t2); }
                if (sv.lo < slo) slo = sv.lo;
                if (sv.hi > shi) shi = sv.hi;
                if (cv.lo < clo) clo = cv.lo;
                if (cv.hi > chi) chi = cv.hi;
            }
            slo = fmax_(-1.0, dn1(slo - 1e-12)); shi = fmin_(1.0, up1(shi + 1e-12));
            clo = fmax_(-1.0, dn1(clo - 1e-12)); chi = fmin_(1.0, up1(chi + 1e-12));
            iv term = sub(mul(pt(v->d[j - 1]), mk(clo, chi)), mul(pt(v->c[j - 1]), mk(slo, shi)));
            Q = add(Q, term);
        }
        iv diff = sub(saw, Q);
        if (diff.hi > cmax) cmax = diff.hi;
    }
    v->two_CN_hi = up1(2.0 * cmax);
}

static void init_p4_tables(void)
{
    if (!certify_airy_zero_constants()) nfail++;
    init_vaaler_deg(&V_DEGS[0], 1);
    init_vaaler_deg(&V_DEGS[1], 2);
    init_vaaler_deg(&V_DEGS[2], 3);
    init_vaaler_deg(&V_DEGS[3], 7);
    init_vaaler_deg(&V_DEGS[4], 15);
}

static double lo9(double x)
{
    double y = dn1(x * 1e9);
    long long c;
    if (y <= 0.0) return 0.0;
    c = (long long)y;
    return (double)c / 1e9;
}

static double hi9(double x)
{
    double y = up1(x * 1e9);
    long long c;
    if (y <= 0.0) return 0.0;
    c = (long long)y;
    if ((double)c < y) c++;
    return (double)c / 1e9;
}

/* Elliptic integrals I~(eps, y) and J2~(eps, y) on NQUAD = 512 */
static iv sh_norm(iv eps_box, double y)
{
    iv ey = eexp(y);
    iv emy = divp(pt(1.0), ey);
    iv res = mul(pt(0.5), sub(ey, mul(eps_box, emy)));
    if (res.lo < 0.0) res.lo = 0.0;
    return res;
}

static iv I_norm(iv eps_box, double y)
{
    iv s = sh_norm(eps_box, y);
    iv s2 = mul(s, s);
    iv sum = pt(0.0);
    for (int j = 0; j < NQUAD; j++) {
        iv rad = add(s2, mul(eps_box, SIN2_CELL[j]));
        sum = add(sum, isqrt(rad));
    }
    return mul(sum, QUAD_W);
}

static double sawtooth_bulk_coeff_hi(iv eps_box, double ha)
{
    const int MR = 32;
    iv DY = divp(pt(ha), pt((double)MR));
    iv s_r2[32];
    for (int r = 0; r < MR; r++) {
        double yr_hi = mul(pt((double)(r + 1)), pt(DY.hi)).hi;
        iv sr = sh_norm(eps_box, yr_hi);
        s_r2[r] = mul(sr, sr);
    }
    iv tot = pt(0.0);
    for (int j = 0; j < NQUAD; j++) {
        iv esin2 = mul(eps_box, SIN2_CELL[j]);
        double int_lo = 0.0;
        for (int r = 0; r < MR; r++) {
            iv rad = add(s_r2[r], esin2);
            double term_lo = divp(pt(DY.lo), pt(isqrt(rad).hi)).lo;
            int_lo = dn1(int_lo + term_lo);
        }
        if (!(int_lo > 0.0)) { nfail++; return 1e300; }
        tot = add(tot, divp(pt(1.0), isqrt(pt(int_lo))));
    }
    return mul(divp(QUAD_W, mul(pt(2.0), isqrt(PI))), tot).hi;
}

/* Dyadic Double-Bonnet band sawtooth bound on [B_1, B_2] divided by kap */
static double sawtooth_band_term_hi(iv eps_box, double ha, double sh2_2_hi, double kap)
{
    iv s0 = sh_norm(eps_box, 0.0);
    iv s0_2 = mul(s0, s0);
    iv sha = sh_norm(eps_box, ha);
    iv sha_2 = mul(sha, sha);

    /* Heuristic l1 = kap^{-4/3} */
    iv K = pt(kap);
    iv k13 = icbrt(K);
    double l1_d = divp(pt(1.0), mul(mul(k13, k13), mul(k13, k13))).hi;
    iv L1 = pt(l1_d);
    double s1_const = mul(pt(0.5), isqrt(L1)).hi;

    iv tot = pt(0.0);
    for (int j = 0; j < NQUAD; j++) {
        iv es2 = mul(eps_box, SIN2_CELL[j]);
        double v0_lo = add(s0_2, es2).lo;
        double vh_lo = add(sha_2, es2).lo;
        if (!(vh_lo > 0.0)) { nfail++; return 1e300; }

        double cell_hi = 0.0;
        double v0_eff = v0_lo;
        if (v0_lo < l1_d) {
            cell_hi = up1(cell_hi + s1_const);
            v0_eff = dn1(v0_lo + l1_d);
        }
        if (!(v0_eff > 0.0)) { nfail++; return 1e300; }

        /* Dyadic split of [v0_eff, vh_lo] by factor 2 when vh_lo > 2 * v0_eff so h-growth cancels! */
        double cur_v = v0_eff;
        while (up1(2.0 * cur_v) < vh_lo) {
            double nxt_v = dn1(2.0 * cur_v);
            /* On [cur_v, nxt_v], b - b0 >= cur_v * kap^2, and B_2 - b >= (vh_lo - nxt_v) * kap^2:
             * |psi'(nxt)| >= sqrt((vh_lo - nxt_v) * kap^2) / (pi * kap^2 * sh2_2_hi) = sqrt(vh_lo - nxt_v) / (pi * kap * sh2_2_hi).
             * Double-Bonnet / kap <= (pi * sh2_2_hi) / (16 * kap * sqrt(cur_v) * sqrt(vh_lo - nxt_v))! */
            double gap_lo = dn1(vh_lo - nxt_v);
            if (!(gap_lo > 0.0)) break;
            iv denom = mul(pt(16.0), mul(K, mul(isqrt(pt(cur_v)), isqrt(pt(gap_lo)))));
            iv piece = divp(mul(PI, pt(sh2_2_hi)), denom);
            cell_hi = up1(cell_hi + piece.hi);
            cur_v = nxt_v;
        }

        /* Top piece [cur_v, B_2] with optimal cut L2 near B_2 */
        double A_d = 0.5 / sqrt_seed(vh_lo);
        double B_d = (3.14159265 * sh2_2_hi) / (16.0 * kap * sqrt_seed(cur_v));
        double ratio_d = B_d / (2.0 * A_d);
        double cr = cbrt_seed(ratio_d);
        double l2_d = cr * cr;
        if (l2_d <= 1e-30) l2_d = 1e-30;
        iv L2 = pt(l2_d);

        iv sq_vh = isqrt(pt(vh_lo));
        double sl2 = mul(pt(0.5), pt(fmin_(isqrt(L2).hi, divp(L2, sq_vh).hi))).hi;
        iv mid_top = divp(mul(PI, pt(sh2_2_hi)),
                          mul(pt(16.0), mul(K, mul(isqrt(pt(cur_v)), isqrt(L2)))));
        cell_hi = up1(cell_hi + up1(sl2 + mid_top.hi));
        tot = add(tot, pt(cell_hi));
    }
    return mul(divp(QUAD_W, PI), tot).hi;
}

/* Certified upper bound on (psi(-2q) - psi(0.5*kap^2*(eps_hi + eta_b))) / kap */
static double dpsi_ang_split_hi(iv eps_box, double hb, double eta_b)
{
    const int MY = 64;
    iv DY = divp(pt(hb), pt((double)MY));
    iv Delta = mul(pt(2.0), add(sub(pt(eps_box.hi), pt(eps_box.lo)), pt(eta_b)));
    double sqD_hi = isqrt(Delta).hi;
    double s_hi = 0.0;
    for (int j = 0; j < MY; j++) {
        double y_lo = mul(pt((double)j), pt(DY.lo)).lo;
        iv ey = eexp(y_lo);
        iv emy = divp(pt(1.0), ey);
        double sqA_lo = sub(ey, mul(pt(eps_box.hi), emy)).lo;
        double term = sqD_hi;
        if (sqA_lo > 0.0) {
            double alt = divp(Delta, pt(sqA_lo)).hi;
            if (alt < term) term = alt;
        }
        s_hi = up1(s_hi + term);
    }
    iv emhb = divp(pt(1.0), eexp(hb));
    iv p1 = divp(mul(pt(eps_box.hi), sub(pt(1.0), emhb)), PI);
    iv p2 = divp(mul(pt(s_hi), pt(DY.hi)), mul(pt(2.0), PI));
    return add(p1, p2).hi;
}

/* Stage 1 fast 1-shot analytic Maclaurin cell check (used on first cell (0, hmin] and thin base!) */
typedef struct {
    double ma, mb;
    int mb_inf;
    iv eps_box;
    double ha, hb;
    iv I0_iv, Iha_iv, Ihb_iv;
    double bulk_saw_c;
    double dsinh_hi, dI_hi, dI_lo, sh2_2_hi;
    double D0_hi, tau_bulk_base;
    int use_inner_D0;
    double mu_shift_rhs_lo; /* (sinh(0.25)/2) * (e^{-0.25} - eps_hi * e^{0.25}) */
    double em_mb_lo;        /* exp(-mb) if !mb_inf, else 0 */
    double em_025_lo;       /* exp(-0.25) */
} s4_ctx_t;

static void s4_ctx_init(s4_ctx_t *c, double ma, double mb, int mb_inf, iv eps_box, double ha, double hb)
{
    c->ma = ma; c->mb = mb; c->mb_inf = mb_inf; c->eps_box = eps_box;
    c->ha = ha; c->hb = hb;
    c->I0_iv  = I_norm(eps_box, 0.0);
    c->Iha_iv = I_norm(eps_box, ha);
    c->Ihb_iv = I_norm(eps_box, hb);
    c->bulk_saw_c = sawtooth_bulk_coeff_hi(eps_box, ha);

    iv ehb = eexp(hb), emhb = divp(pt(1.0), ehb);
    iv e2hb = eexp(up1(2.0 * hb)), em2hb = divp(pt(1.0), e2hb);
    iv eps_lo_sq = mul(pt(eps_box.lo), pt(eps_box.lo));

    c->dsinh_hi = mul(pt(0.5), add(sub(ehb, pt(1.0)), mul(pt(eps_box.hi), sub(pt(1.0), emhb)))).hi;
    double dI1 = up1(c->Ihb_iv.hi - c->I0_iv.lo);
    double dI2 = mul(mul(pt(2.0), PI), pt(c->dsinh_hi)).hi;
    c->dI_hi = fmin_(dI1 > 0.0 ? dI1 : dI2, dI2);
    double dIl = dn1(c->Iha_iv.lo - c->I0_iv.hi);
    c->dI_lo = (dIl > 0.0) ? dIl : 0.0;
    c->sh2_2_hi = mul(pt(0.5), sub(e2hb, mul(eps_lo_sq, em2hb))).hi;

    iv LB = pt(1.0);
    iv lb32 = mul(LB, isqrt(LB));
    if (ma >= 0.28) {
        c->use_inner_D0 = 1;
        iv sh2_1 = mul(pt(0.5), sub(pt(1.0), eps_lo_sq));
        c->D0_hi = mul(LB, icbrt(mul(sh2_1, sh2_1))).hi;
        c->tau_bulk_base = divp(pt(3.0), mul(mul(pt(8.0), PI), lb32)).hi;
    } else {
        c->use_inner_D0 = 0;
        iv sh2 = pt(c->sh2_2_hi);
        c->D0_hi = mul(LB, icbrt(mul(sh2, sh2))).hi;
        c->tau_bulk_base = divp(pt(7.0), mul(mul(pt(24.0), PI), lb32)).hi;
    }

    iv e025 = eexp(0.25), em025 = divp(pt(1.0), e025);
    iv sh025 = mul(pt(0.5), sub(e025, em025));
    iv diff025 = sub(em025, mul(pt(eps_box.hi), e025));
    c->mu_shift_rhs_lo = (diff025.lo > 0.0) ? mul(mul(pt(0.5), sh025), pt(diff025.lo)).lo : -1.0;
    c->em_mb_lo = mb_inf ? 0.0 : eexp(-up1(mb)).lo;
    c->em_025_lo = em025.lo;
}

/* ==========================================================================
 * Self-Certified Fejer-Vaaler Amplitude Bound & Zero-libm Outward-Rounded arccos
 * ========================================================================== */
static double vaaler_2qmax_cert(void)
{
    const double c1 = -0.2670774715459477, c2 = -0.0795774715459477, c3 = -0.0170774715459477;
    const double d1 = 0.1875, d2 = 0.1250, d3 = 0.0625;
    const int NV = 4096;
    double qm = 0.0;
    iv TWO_PI = mul(pt(2.0), PI);
    for (int i = 0; i < NV; i++) {
        iv X = mk((double)i / (double)NV, (double)(i + 1) / (double)NV);
        iv t1 = mul(TWO_PI, X), t2 = mul(pt(2.0), t1), t3 = mul(pt(3.0), t1);
        iv q3 = add(add(mul(pt(c1), esin_pos_iv(t1)), mul(pt(d1), ecos_pos_iv(t1))),
                add(add(mul(pt(c2), esin_pos_iv(t2)), mul(pt(d2), ecos_pos_iv(t2))),
                    add(mul(pt(c3), esin_pos_iv(t3)), mul(pt(d3), ecos_pos_iv(t3)))));
        double a = fmax_(fabs_(q3.lo), fabs_(q3.hi));
        if (a > qm) qm = a;
    }
    return up1(2.0 * qm);
}

static double asin_small_seed(double y)
{
    double y2 = y * y;
    double a = y * (1.0 + y2 * (0.16666666666666666 + y2 * (0.075 + y2 * (0.044642857142857144 + y2 * 0.030381944444444444))));
    for (int it = 0; it < 2; it++) {
        double a2 = a * a;
        double sm = a * (1.0 - a2 * (0.16666666666666666 - a2 * (0.008333333333333333 - a2 * (0.0001984126984126984 - a2 * 2.7557319223985893e-6))));
        double cm = 1.0 - a2 * (0.5 - a2 * (0.041666666666666664 - a2 * (0.001388888888888889 - a2 * 2.48015873015873e-5)));
        a -= (sm - y) / cm;
        if (a < 0.0) a = 0.0;
        if (a > 0.85) a = 0.85;
    }
    return a;
}

static double asin_small_lo(double y)
{
    if (y <= 0.0) return 0.0;
    double a = asin_small_seed(y);
    double cand = fmax_(0.0, dn1(a - 1e-13));
    if (esin(cand).hi <= y) return cand;
    cand = fmax_(0.0, dn1(a - 1e-10));
    if (esin(cand).hi <= y) return cand;
    double lo = 0.0, hi = fmin_(0.86, a + 1e-6);
    while (esin(hi).hi <= y && hi < 0.90) hi += 1e-4;
    for (int it = 0; it < 40; it++) {
        double mid = 0.5 * (lo + hi);
        if (esin(mid).hi <= y) lo = mid; else hi = mid;
    }
    return lo;
}

static double asin_small_hi(double y)
{
    if (y <= 0.0) return 0.0;
    double a = asin_small_seed(y);
    double cand = up1(a + 1e-13);
    if (esin(cand).lo >= y) return cand;
    cand = up1(a + 1e-10);
    if (esin(cand).lo >= y) return cand;
    double lo = fmax_(0.0, a - 1e-6), hi = fmin_(0.90, a + 1e-4);
    while (esin(hi).lo < y && hi < 1.0) hi += 1e-3;
    for (int it = 0; it < 40; it++) {
        double mid = 0.5 * (lo + hi);
        if (esin(mid).lo >= y) hi = mid; else lo = mid;
    }
    return hi;
}

static iv iacos01(iv X)
{
    double xl = fmax_(0.0, fmin_(1.0, X.lo));
    double xh = fmax_(0.0, fmin_(1.0, X.hi));
    iv HPI = mul(pt(0.5), PI);

    double th_hi;
    if (xl <= 0.0) th_hi = HPI.hi;
    else if (xl <= 0.70710678) th_hi = up1(HPI.hi - asin_small_lo(xl));
    else {
        double y_hi = sqrt_hi(fmax_(0.0, up1(1.0 - dn1(xl * xl))));
        th_hi = asin_small_hi(y_hi);
    }

    double th_lo;
    if (xh >= 1.0) th_lo = 0.0;
    else if (xh <= 0.70710678) th_lo = fmax_(0.0, dn1(HPI.lo - asin_small_hi(xh)));
    else {
        double d = dn1(1.0 - up1(xh * xh));
        th_lo = (d > 0.0) ? asin_small_lo(sqrt_lo(d)) : 0.0;
    }
    return mk(th_lo, th_hi);
}

static double psi_polar_exact_lo(double beta_out, double rho_hi)
{
    if (beta_out >= 0.5) return 0.0;
    if (beta_out <= 0.0) {
        double span = dn1(1.0 - rho_hi);
        return (span > 0.0) ? divp(pt(span), mul(pt(2.0), PI)).lo : 0.0;
    }
    iv S2 = mul(pt(2.0), pt(beta_out));
    if (S2.hi >= 1.0) return 0.0;
    iv S = isqrt(S2);
    if (rho_hi <= S.lo) {
        iv t1 = isqrt(sub(pt(1.0), S2));
        iv ac = iacos01(S);
        iv diff = sub(t1, mul(S, ac));
        return (diff.lo > 0.0) ? divp(pt(diff.lo), mul(pt(2.0), PI)).lo : 0.0;
    }
    if (rho_hi >= 1.0) return 0.0;
    if (rho_hi <= S.hi) {
        iv SH2 = mul(pt(S.hi), pt(S.hi));
        if (SH2.hi >= 1.0) return 0.0;
        iv t1 = isqrt(sub(pt(1.0), SH2));
        iv ac = iacos01(pt(S.hi));
        iv diff = sub(t1, mul(pt(S.hi), ac));
        return (diff.lo > 0.0) ? divp(pt(diff.lo), mul(pt(2.0), PI)).lo : 0.0;
    }
    double su = S.hi;
    iv SU = pt(su), SU2 = mul(SU, SU);
    iv R0 = pt(rho_hi), R02 = mul(R0, R0);
    if (SU2.hi >= R02.lo) return 0.0;
    iv t1 = isqrt(sub(pt(1.0), SU2));
    iv t2 = isqrt(sub(R02, SU2));
    iv ac1 = iacos01(SU);
    iv ac2 = iacos01(divp(SU, R0));
    iv tot = sub(sub(t1, t2), mul(SU, sub(ac1, ac2)));
    return (tot.lo > 0.0) ? divp(pt(tot.lo), mul(pt(2.0), PI)).lo : 0.0;
}

static double F_paired_2sqrt_lo(double beta, double eps_hi)
{
    if (beta <= 0.0) return 0.0;
    if (beta >= eps_hi) {
        double sp = sqrt_lo(dn1(2.0 * dn1(beta + eps_hi)));
        double sm = sqrt_lo(fmax_(0.0, dn1(2.0 * dn1(beta - eps_hi))));
        return dn1(0.5 * dn1(sp + sm));
    }
    return dn1(0.5 * sqrt_lo(dn1(2.0 * beta)));
}

static long M_cert_fast_lo(double beta, double f_ok_pre, iv eps_box, double kap_a)
{
    long res = (beta >= 0.0) ? 1 : 0;
    double k2_lo = dn1(kap_a * kap_a);
    double k2_hi = up1(kap_a * kap_a);
    double b_lo = dn1(0.5 * dn1(k2_lo * beta));
    double q_hi = up1(0.25 * up1(eps_box.hi * k2_hi));

    if (b_lo >= up1(1.0 + q_hi)) {
        if (3 > res) res = 3;
    }
    double diff_2q = dn1(b_lo - up1(2.0 * q_hi));
    if (diff_2q > 0.0) {
        long m_int = (long)sqrt_lo(diff_2q);
        long c_cmp = 1 + 2 * m_int;
        if (c_cmp > res) res = c_cmp;
    }

    {
        double f_ok = (f_ok_pre >= 0.0) ? f_ok_pre : F_over_kap_lo(beta, eps_box);
        double F_lo = dn1(kap_a * f_ok);
        double e_use = E_ANG.hi;
        if (beta > eps_box.hi) {
            double d_lo = dn1(beta - eps_box.hi);
            if (d_lo > 0.0) {
                double d32_lo = dn1(d_lo * sqrt_lo(d_lo));
                double den_lo = dn1(SQRT2.lo * dn1(kap_a * d32_lo));
                if (den_lo > 0.0) {
                    double w_hi = up1(eps_box.hi / den_lo);
                    if (w_hi < 0.98) {
                        double d_hi = up1(0.7427231 * w_hi);
                        double arg_fl = dn1(dn1(0.5 * F_lo) - d_hi);
                        if (arg_fl >= 0.0) {
                            long m_sh = 1 + 2 * (long)arg_fl;
                            if (m_sh > res) res = m_sh;
                        }
                        double er_hi = up1(1.0 + up1(2.0 * d_hi));
                        if (er_hi < e_use) e_use = er_hi;
                    }
                }
            }
        }
        if (beta <= eps_box.lo) {
            double arg_tp = dn1(dn1(0.5 * F_lo) - 0.3185);
            if (arg_tp >= 0.0) {
                long m_tp = 2 * (long)arg_tp;
                if (m_tp > res) res = m_tp;
            }
        }
        double rem = dn1(F_lo - e_use);
        if (rem > 0.0) {
            long m_ph = (long)rem;
            if ((double)m_ph < rem) m_ph++;
            if (m_ph > res) res = m_ph;
        }
    }

    long max_possible = 1000000000L;
    double sum_2q = up1(b_lo + up1(2.0 * q_hi));
    if (sum_2q >= 0.0) max_possible = 1 + 2 * (long)sqrt_hi(sum_2q);

    if (res < max_possible && q_hi > 1e-4 && b_lo <= up1(24.0 * q_hi + 80.0) && q_hi <= 1600.0) {
        double q_lo = dn1(0.25 * dn1(eps_box.lo * k2_lo));
        double dq = q_hi - q_lo;
        int nsub = (dq <= 0.25) ? 1 : ((dq <= 4.0) ? 4 : 8);
        long min_s = 1000000000L;
        for (int s = 0; s < nsub; s++) {
            double q1 = dn1(q_lo + (dq * (double)s) / (double)nsub);
            if (q1 < q_lo) q1 = q_lo;
            double q2 = (s == nsub - 1) ? q_hi : up1(q_lo + (dq * (double)(s + 1)) / (double)nsub);
            if (q2 > q_hi) q2 = q_hi;
            long ms = mathieu_sturm_iv_lo(b_lo, mk(q1, q2));
            if (ms < min_s) min_s = ms;
        }
        if (min_s > res) res = min_s;
    }
    return res;
}

/* ==========================================================================
 * Front A: Pure-Monotone Stage 4 + Precomputed Zero-Sqrt-Loop Radial Bridge
 * ========================================================================== */

static int s4_monotone_eval_at(const s4_ctx_t *c, double kap0)
{
    iv K = pt(kap0);
    iv k13 = icbrt(K);
    iv k23 = mul(pt(k13.lo), pt(k13.lo));
    iv D0 = pt(c->D0_hi);
    iv one_p_e = add(pt(1.0), pt(c->eps_box.lo));
    if (!(mul(mul(pt(0.25), mul(one_p_e, one_p_e)), k23).lo > D0.hi)) return 0;

    double tau_bulk = c->tau_bulk_base;
    if (c->use_inner_D0) {
        iv s1 = mul(pt(0.5), sub(pt(1.0), pt(c->eps_box.hi)));
        if (!(s1.lo > 0.0)) return 0;
        iv w_low = divp(mul(SQRT2, pt(c->eps_box.hi)), mul(mul(pt(2.0), K), mul(s1, mul(s1, s1))));
        if (!(w_low.hi < 0.98)) return 0;
        double tb_alt = divp(mul(pt(1.5), w_low), PI).hi;
        if (tb_alt > tau_bulk) tau_bulk = tb_alt;
    }

    int b_gt_2q = (c->eps_box.hi < 1.0) &&
        (mul(mul(pt(0.25), mul(sub(pt(1.0), pt(c->eps_box.hi)), sub(pt(1.0), pt(c->eps_box.hi)))), k23).lo >= D0.hi);
    int has_ms = (c->ma >= 0.28 && c->mu_shift_rhs_lo > 0.0 && divp(D0, pt(k23.lo)).hi <= c->mu_shift_rhs_lo);
    double km0 = has_ms ? mul(K, pt(c->em_025_lo)).lo : (!c->mb_inf ? mul(K, pt(c->em_mb_lo)).lo : -1.0);
    if (!(km0 > 0.0)) return 0;
    double dcap = has_ms ? up1(c->hb + 0.25) : up1(c->hb + c->mb);

    double tb_dn = tau_band_cert_hi(c->ma, dcap, km0, b_gt_2q);
    if (!(tb_dn < 1e8)) return 0;
    double L_tp = up1(0.5 + tb_dn);
    if (has_ms) {
        double l_ric = 1e9;
        if (tau_tp_best_cert_hi(dn1(c->ma - 0.25), dcap, km0, &l_ric) && l_ric < L_tp) L_tp = l_ric;
    }
    iv c_tp = sub(pt(0.5), pt(L_tp));
    double eta0 = fmin_(0.5, 0.8 / sqrt_hi(kap0));
    iv ETA0 = pt(eta0);
    iv w_ang = divp(pt(c->eps_box.hi), mul(mul(SQRT2, K), mul(ETA0, isqrt(ETA0))));
    iv ER = E_ANG;
    if (w_ang.hi < 0.95) {
        iv er_c = add(pt(1.0), divp(mul(pt(14.0), w_ang), mul(pt(3.0), PI)));
        if (er_c.hi < ER.hi) ER = pt(er_c.hi);
    }
    double dpsi_hi = dpsi_ang_split_hi(c->eps_box, c->hb, eta0);
    iv t_bp = mul(sub(pt(0.5), pt(tau_bulk)), pt(c->I0_iv.lo));
    iv t_tp = (c_tp.lo >= 0.0) ? mul(pt(c_tp.lo), pt(c->dI_lo))
                               : mk(dn1(c_tp.lo * c->dI_hi), up1(c_tp.lo * c->dI_lo));
    iv perim = divp(sub(add(t_bp, t_tp), mul(ER, pt(c->dsinh_hi))), PI);
    if (!(perim.lo > 0.0)) return 0;

    double jump_hi = fmax_(0.0, sub(sub(pt(0.5), pt(tau_bulk)), pt(c_tp.lo)).hi);
    iv e_diff = pt(fmax_(0.0, sub(E_ANG, pt(ER.lo)).hi));
    iv ang_sp = mul(e_diff, add(pt(dpsi_hi), divp(pt(up1(1.0 + up1(tau_bulk + L_tp))), K)));
    iv Db_k2 = divp(D0, pt(k23.lo));
    double sq_Db = isqrt(Db_k2).hi;
    iv s0 = sh_norm(c->eps_box, 0.0);
    iv s0_2 = mul(s0, s0);
    double f_sum_hi = 0.0;
    for (int j = 0; j < NQUAD; j++) {
        double u_lo = add(s0_2, mul(c->eps_box, SIN2_CELL[j])).lo;
        double term = sq_Db;
        if (u_lo > 0.0) {
            double alt = divp(Db_k2, isqrt(pt(u_lo))).hi;
            if (alt < term) term = alt;
        }
        f_sum_hi = up1(f_sum_hi + term);
    }
    iv delta_t = mul(pt(jump_hi), mul(divp(QUAD_W, PI), pt(f_sum_hi)));
    iv saw_tot = add(divp(pt(c->bulk_saw_c), isqrt(K)),
                     pt(sawtooth_band_term_hi(c->eps_box, c->ha, c->sh2_2_hi, kap0)));
    iv g = sub(sub(sub(perim, ang_sp), delta_t), add(saw_tot, divp(E_ANG, K)));
    return (g.lo >= 0.0) ? 1 : 0;
}

static int s4_monotone_only_k0(const s4_ctx_t *c, double *k0_out)
{
    double lo = (c->hb > 0.0) ? fmax_(4.0, 1.0 / c->hb) : 4.0;
    double hi = lo;
    int found = 0;
    if (s4_monotone_eval_at(c, lo)) {
        hi = lo; lo = 4.0; found = 1;
    } else {
        hi = 2.0 * lo;
        for (int p = 0; p < 22; p++) {
            if (s4_monotone_eval_at(c, hi)) { found = 1; break; }
            lo = hi;
            hi *= 2.0;
        }
    }
    if (!found) return 0;
    for (int it = 0; it < 10; it++) {
        double mid = 0.5 * (lo + hi);
        if (s4_monotone_eval_at(c, mid)) hi = mid; else lo = mid;
    }
    if (!s4_monotone_eval_at(c, hi)) { nfail++; return 0; }
    *k0_out = hi;
    return 1;
}

static long m_analytic_lo(double beta, double f_ok, double sq_diff, double inv_d32,
                          double eps_lo, double k2_lo, double one_p_q_hi, double kap, double inv_kap_hi,
                          double *b_lo_out)
{
    long res = (beta >= 0.0) ? 1 : 0;
    double b_lo = dn1(0.5 * dn1(k2_lo * beta));
    *b_lo_out = b_lo;
    if (b_lo >= one_p_q_hi && 3 > res) res = 3;
    if (sq_diff > 0.0) {
        long c_cmp = 1 + 2 * (long)dn1(kap * sq_diff);
        if (c_cmp > res) res = c_cmp;
    }
    double F_lo = dn1(kap * f_ok);
    double e_use = E_ANG.hi;
    double w_hi = up1(inv_d32 * inv_kap_hi);
    if (w_hi < 0.98) {
        double d_hi = up1(0.7427231 * w_hi);
        double arg_fl = dn1(dn1(0.5 * F_lo) - d_hi);
        if (arg_fl >= 0.0) {
            long m_sh = 1 + 2 * (long)arg_fl;
            if (m_sh > res) res = m_sh;
        }
        double er_hi = up1(1.0 + up1(2.0 * d_hi));
        if (er_hi < e_use) e_use = er_hi;
    }
    if (beta <= eps_lo) {
        double arg_tp = dn1(dn1(0.5 * F_lo) - 0.3185);
        if (arg_tp >= 0.0) {
            long m_tp = 2 * (long)arg_tp;
            if (m_tp > res) res = m_tp;
        }
    }
    double rem = dn1(F_lo - e_use);
    if (rem > 0.0) {
        long m_ph = (long)rem;
        if ((double)m_ph < rem) m_ph++;
        if (m_ph > res) res = m_ph;
    }
    return res;
}

static double vaaler_vdc_outer_hi(double mus_min, double mu2_min, double ko, double q2max)
{
    const double c_abs[3] = {0.2670774715459477, 0.0795774715459477, 0.0170774715459477};
    const double d_abs[3] = {0.1875, 0.1250, 0.0625};
    iv KO = pt(ko);

    iv ems = eexp(mus_min), emms = divp(pt(1.0), ems);
    iv a_s = mul(pt(0.5), sub(ems, emms));
    iv em2 = eexp(mu2_min), emm2 = divp(pt(1.0), em2);
    iv A2  = mul(pt(0.5), sub(em2, emm2));
    iv tau_s = divp(pt(a_s.lo), isqrt(add(mul(a_s, a_s), pt(1.0))));
    if (!(tau_s.lo > 0.0)) return 1e9;

    double best = 1e300;
    static const double ETAS[4] = {0.06, 0.10, 0.15, 0.22};
    for (int ie = 0; ie < 4; ie++) {
        iv ETA = pt(ETAS[ie]);
        iv th_cap = isqrt(ETA); /* <= arcsin(sqrt(eta)) */
        iv phip_max = divp(PI, mul(mul(pt(2.0), pt(tau_s.lo)), pt(th_cap.lo)));
        if (phip_max.hi > 200.0) continue;

        double tot_hi = 0.0;
        for (int j = 1; j <= 3; j++) {
            iv amp = mul(pt(2.0), isqrt(add(mul(pt(c_abs[j - 1]), pt(c_abs[j - 1])),
                                            mul(pt(d_abs[j - 1]), pt(d_abs[j - 1])))));
            int m_max = (int)(up1((double)j * phip_max.hi + 0.5));
            double sj_hi = 1.0;
            for (int m = j; m <= m_max; m++) {
                double lhs = (m == j) ? (double)j : dn1((double)m - 0.5);
                iv th_cand = divp(mul(PI, pt((double)j)), mul(pt(2.0), mul(pt(tau_s.lo), pt(lhs))));
                double th_jm_hi = fmin_(mul(pt(0.5), PI).hi, th_cand.hi);
                /* cos(th_jm_hi) lower bound: cos(x) = sin(pi/2 - x) >= 0 */
                double co_arg_lo = dn1(mul(pt(0.5), PI).lo - th_jm_hi);
                double cos_lo = (co_arg_lo > 0.0) ? fmax_(0.0, esin(co_arg_lo).lo) : 0.0;
                double a_jm_lo = fmax_(a_s.lo, mul(pt(A2.lo), pt(cos_lo)).lo);
                iv AJM = pt(a_jm_lo);
                iv tau_jm = divp(AJM, isqrt(add(mul(AJM, AJM), pt(1.0))));
                iv sin_hi_iv = (th_jm_hi >= 1.570796) ? pt(1.0) : pt(fmin_(1.0, esin(th_jm_hi).hi));
                iv th3 = mul(pt(th_jm_hi), mul(pt(th_jm_hi), pt(th_jm_hi)));
                iv tau3 = mul(pt(tau_jm.lo), mul(pt(tau_jm.lo), pt(tau_jm.lo)));
                iv lam2_lo = divp(mul(mul(PI, PI), pt(tau3.lo)),
                                  mul(KO, mul(th3, sin_hi_iv)));
                if (!(lam2_lo.lo > 0.0)) { sj_hi = 1e30; break; }
                iv term_m = (m == j)
                    ? add(pt(1.0), divp(SQRT2, isqrt(mul(pt((double)j), pt(lam2_lo.lo)))))
                    : add(pt(3.0), divp(mul(pt(2.0), SQRT2), isqrt(mul(pt((double)j), pt(lam2_lo.lo)))));
                sj_hi = up1(sj_hi + term_m.hi);
            }
            tot_hi = up1(tot_hi + mul(amp, pt(sj_hi)).hi);
        }
        iv cap_modes = divp(mul(ETA, isqrt(ETA)), mul(mul(pt(6.0), PI), sub(pt(1.0), ETA)));
        iv cap_err = mul(pt(q2max), add(cap_modes, divp(pt(1.0), KO)));
        double cand = add(divp(pt(tot_hi), KO), cap_err).hi;
        if (cand < best) best = cand;
    }
    return best;
}

static double dpsi_cut_hi(double H, double eps_hi_at_cut)
{
    iv rho_iv = eexp(-H);
    double r_hi = rho_iv.hi, r_lo = rho_iv.lo;
    const int MYS = 96;
    iv DYS = divp(pt(H), pt((double)MYS));
    double diff_hi = 0.0;
    iv es_sq = mul(pt(eps_hi_at_cut), pt(eps_hi_at_cut));
    for (int j = 0; j < MYS; j++) {
        double ya_lo = mul(pt((double)j), pt(DYS.lo)).lo;
        double yb_hi = mul(pt((double)(j + 1)), pt(DYS.hi)).hi;
        iv eyb = eexp(yb_hi), emyb = divp(pt(1.0), eyb);
        double hi1 = mul(mul(pt(0.5), pt(r_hi)), add(eyb, mul(pt(eps_hi_at_cut), emyb))).hi;
        iv e2ya = eexp(2.0 * ya_lo), em2ya = divp(pt(1.0), e2ya);
        iv arg2 = sub(sub(e2ya, pt(1.0)), mul(es_sq, sub(pt(1.0), em2ya)));
        double lo2 = (arg2.lo > 0.0) ? mul(mul(pt(0.5), pt(r_lo)), isqrt(arg2)).lo : 0.0;
        diff_hi = up1(diff_hi + mul(pt(up1(hi1 - lo2)), pt(DYS.hi)).hi);
    }
    return divp(pt(up1(0.5 * r_hi + diff_hi)), PI).hi;
}

static double vaaler_vdc_bulk_hi(double ma, double ha, double hb, double ko)
{
    const double c_abs[3] = {0.2670774715459477, 0.0795774715459477, 0.0170774715459477};
    const double d_abs[3] = {0.1875, 0.1250, 0.0625};
    iv KO = pt(ko);
    iv rho_ha = eexp(-dn1(ha));
    iv kap_in_hi = mul(KO, pt(rho_ha.hi));

    iv ema = eexp(dn1(ma)), emma = divp(pt(1.0), ema);
    iv tanh_ma = divp(sub(ema, emma), add(ema, emma));
    double eps1_hi = mul(emma, emma).hi;
    iv one_m_e1 = sub(pt(1.0), pt(eps1_hi));
    iv one_m_rha = sub(pt(1.0), pt(rho_ha.hi));
    if (!(one_m_e1.lo > 0.0 && one_m_rha.lo > 0.0 && tanh_ma.lo > 0.0)) return 1e9;

    iv ETA_IN = pt(0.16);
    iv V1_b = divp(PI, mul(isqrt(mul(pt(2.0), ETA_IN)), mul(one_m_e1, one_m_rha)));
    iv lam2_b = divp(mul(mul(PI, PI), pt(tanh_ma.lo)), mul(mul(pt(4.0), pt(up1(hb))), kap_in_hi));
    if (!(lam2_b.lo > 0.0)) return 1e9;

    double tot_hi = 0.0;
    for (int j = 1; j <= 3; j++) {
        iv amp = mul(pt(2.0), isqrt(add(mul(pt(c_abs[j - 1]), pt(c_abs[j - 1])),
                                        mul(pt(d_abs[j - 1]), pt(d_abs[j - 1])))));
        iv n_blk = add(mul(pt((double)j), V1_b), pt(2.0));
        iv per_blk = add(pt(3.0), divp(mul(pt(2.0), SQRT2), isqrt(mul(pt((double)j), pt(lam2_b.lo)))));
        iv sj = add(pt(1.0), mul(n_blk, per_blk));
        tot_hi = up1(tot_hi + mul(amp, sj).hi);
    }
    return divp(pt(tot_hi), KO).hi;
}

static double dpsi_in_ang_ok_hi(double eps1_hi, double rho_ha_hi)
{
    iv term = add(pt(eps1_hi), pt(0.02));
    return mul(divp(mul(pt(2.0), term), PI), pt(rho_ha_hi)).hi;
}

static int find_bulk_plus_tp_outer_kout0(double ma, double ha_min, double hb_val,
                                         double q2max, double *kout0_out)
{
    if (!(ma >= 0.50)) return 0;
    double mu2_min = dn1(ma + ha_min);
    iv rho_ha = eexp(-dn1(ha_min));
    iv rho_hb = eexp(-up1(hb_val));
    double eps1_hi = eexp(-dn1(2.0 * ma)).hi;
    double eps2_hi = eexp(-dn1(2.0 * mu2_min)).hi;

    double F2_ok_lo = divp(pt(I_norm(mk(0.0, eps2_hi), 0.0).lo), PI).lo;
    double F1_ok_lo = divp(mul(pt(rho_hb.lo), pt(I_norm(mk(0.0, eps1_hi), 0.0).lo)), PI).lo;
    double F1_ok_hi = up1(2.0 * rho_ha.hi);
    double dpsi_ang_hi = dpsi_in_ang_ok_hi(eps1_hi, rho_ha.hi);
    double psi_tot_ok_hi = divp(pt(0.5), PI).hi;

    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_hi)), sub(pt(1.0), pt(eps2_hi)))).lo;
    double v1_min = mul(mul(pt(0.25), mul(pt(rho_hb.lo), pt(rho_hb.lo))),
                        mul(sub(pt(1.0), pt(eps1_hi)), sub(pt(1.0), pt(eps1_hi)))).lo;
    if (!(vh_min > 0.0 && v1_min > 0.0)) return 0;

    double bulk_saw_c_in = sawtooth_bulk_coeff_hi(mk(0.0, eps1_hi), dn1(ha_min));

    double lo = 40.0, hi = 80.0;
    int fnd = 0;
    for (int p = 0; p < 46; p++) {
        double ko = (p < 22) ? hi : (0.5 * (lo + hi));
        int ok_g = 0;
        double kap_in_lo = mul(pt(ko), pt(rho_hb.lo)).lo;
        iv KIN = pt(kap_in_lo);
        iv k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));
        double D0_in = icbrt(pt(0.25)).hi;

        double mu_ref = dn1(ma - 0.20);
        double kap_ref = mul(KIN, pt(eexp(-0.20).lo)).lo;
        iv one_m_e1 = sub(pt(1.0), pt(eps1_hi));
        /* Also check mu0(B_bulk) >= ma - 0.20:
         * cosh(2*mu1) - cosh(2*(mu1 - 0.20)) = sinh(0.20)*sinh(2*mu1 - 0.20) >= 0.20 * 0.5 * e^{2*mu1} * (e^{-0.20} - eps1 * e^{0.20}),
         * in inner units 0.5 * kap_in^2 * 0.20 * (e^{-0.20} - eps1 * e^{0.20}) >= D0_in * kap_in^{4/3}! */
        iv e02 = eexp(0.20), em02 = divp(pt(1.0), e02);
        iv sh_shift = sub(em02, mul(pt(eps1_hi), e02));
        int side_ok = (mu_ref >= 0.30 && kap_ref > 5.0 && sh_shift.lo > 0.0 &&
                       mul(pt(0.095), mul(pt(sh_shift.lo), k23)).lo > D0_in &&
                       mul(pt(0.22), mul(mul(one_m_e1, one_m_e1), k23)).lo > D0_in);
        double l_ric = 1e9;
        if (side_ok && tau_tp_best_cert_hi(mu_ref, up1(hb_val + 0.20), kap_ref, &l_ric)) {
            iv s1 = mul(pt(0.5), one_m_e1);
            iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
            iv w_ang = divp(mul(pt(63.0), pt(eps1_hi)), mul(KIN, mul(one_m_e1, mul(one_m_e1, one_m_e1))));
            if (w_low.hi < 0.90 && w_ang.hi < 0.45) {
                double tb_bulk = fmax_(divp(pt(3.0), mul(pt(8.0), PI)).hi, divp(mul(pt(1.5), w_low), PI).hi);
                iv c_bulk = sub(pt(0.5), pt(tb_bulk));
                iv c_tp   = sub(pt(0.5), pt(l_ric));
                if (c_bulk.lo > 0.0 && c_tp.lo > 0.0) {
                    iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                    iv ER = add(VAALER_2C3, mul(mul(pt(4.0), PI), mul(VAALER_SUM_JC, delta_ang)));

                    double df_tr = divp(mul(isqrt(mul(pt(2.0), pt(D0_in))), pt(rho_ha.hi)), pt(k13.lo)).hi;
                    double Fb_lo = fmax_(0.0, dn1(F1_ok_lo - df_tr));
                    iv c_diff = sub(c_bulk, pt(c_tp.hi));
                    iv pos_perim = (c_diff.lo >= 0.0)
                        ? add(mul(c_tp, pt(F2_ok_lo)), mul(pt(c_diff.lo), pt(Fb_lo)))
                        : sub(mul(c_tp, pt(F2_ok_lo)), mul(pt(-c_diff.lo), pt(F1_ok_hi)));

                    iv e_extra = pt(fmax_(0.0, sub(E_ANG, pt(ER.lo)).hi));
                    iv ang_cost = add(mul(ER, pt(psi_tot_ok_hi)), mul(e_extra, pt(dpsi_ang_hi)));
                    iv perim = sub(pos_perim, ang_cost);

                    if (perim.lo > 0.0) {
                        /* Sublinear terms (all strictly decreasing in ko!):
                         * 1) Endpoint + Set-2 transition modes (at most ceil(l_ric - tb) + 2 <= 3 modes * q2max + E_ANG) / ko
                         * 2) Bulk radial sawtooth: bulk_saw_c_in * sqrt(kap_in) / ko <= bulk_saw_c_in * sqrt(rho_ha.hi / ko)
                         * 3) Band radial sawtooth on [B_bulk, B_max] (note between B_bulk and 2q cosh 2mu1, width in beta_out <= 2*D0_in*rho_ha^2/kap_in^{2/3},
                         *    trivial |s| <= 0.5 integral <= 0.5 * df_tr!) + dyadic on [2q cosh 2mu1, B_max]!
                         * 4) Bulk discrete van der Corput + Band discrete van der Corput (plus <= (psi(B_bulk) - psi(2q cosh 2mu1) + 1) * q2max / ko
                         *    for the tiny [B_bulk, 2q cosh 2mu1] transition sliver of width D_b, where psi(B_bulk) - psi(2q cosh 2mu1)
                         *    <= (1/pi)*sqrt(hb / sinh(2*ma)) * (D0_in * kap_in^{1/3}) -> O(ko^{-2/3}) divided by ko!!)! */
                        iv sh2_ma = mul(pt(0.5), sub(eexp(dn1(2.0 * ma)), eexp(-dn1(2.0 * ma))));
                        iv dpsi_tr_modes = divp(mul(isqrt(divp(pt(up1(hb_val)), pt(sh2_ma.lo))),
                                                    mul(pt(D0_in), isqrt(KIN))), PI); /* D0*kap_in^{1/3} <= D0*kap_in^{1/2}! */
                        iv tr_osc = divp(mul(pt(q2max), add(dpsi_tr_modes, pt(4.0))), pt(ko));
                        iv endp   = divp(add(mul(pt(3.0), E_ANG), pt(2.0 * q2max)), pt(ko));

                        iv saw_bulk_ok = mul(pt(bulk_saw_c_in), isqrt(divp(pt(rho_ha.hi), pt(ko))));
                        double cur_v = v1_min, saw_tp_hi = up1(0.5 * df_tr);
                        while (up1(2.0 * cur_v) < vh_min) {
                            double nxt_v = dn1(2.0 * cur_v), gap_lo = dn1(vh_min - nxt_v);
                            if (!(gap_lo > 0.0)) break;
                            saw_tp_hi = up1(saw_tp_hi + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(pt(gap_lo)))))).hi);
                            cur_v = nxt_v;
                        }
                        double A_d = 0.5 / sqrt_seed(vh_min), B_d = (3.14159265 * 0.5) / (16.0 * ko * sqrt_seed(cur_v));
                        double cr = cbrt_seed(B_d / (2.0 * A_d)); iv L2 = pt(fmax_(1e-30, cr * cr));
                        double sl2 = mul(pt(0.5), pt(fmin_(isqrt(L2).hi, divp(L2, isqrt(pt(vh_min))).hi))).hi;
                        saw_tp_hi = up1(saw_tp_hi + up1(sl2 + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(L2))))).hi));

                        double vdc_b  = vaaler_vdc_bulk_hi(ma, ha_min, hb_val, ko);
                        double vdc_tp = vaaler_vdc_outer_hi(dn1(ma), mu2_min, ko, q2max);
                        iv tot_err = add(add(tr_osc, endp), add(add(saw_bulk_ok, pt(saw_tp_hi)), pt(up1(vdc_b + vdc_tp))));
                        if (sub(perim, tot_err).lo >= 0.0) ok_g = 1;
                    }
                }
            }
        }
        if (p < 22) { if (ok_g) { fnd = 1; p = 21; } else { lo = hi; hi *= 2.0; } }
        else { if (ok_g) hi = ko; else lo = ko; }
    }
    if (!fnd) return 0;
    *kout0_out = hi;
    return 1;
}

static int find_decoupled_outer_kout0_fast(double ma, double ha_min, int hb_inf, double hb_val,
                                           double q2max, double *kout0_out, double *Hcut_out)
{
    double mu2_min = dn1(ma + ha_min);
    double best_ko = 1e300, best_hc = -1.0;

    iv TC1 = pt(0.162);
    iv RHO1 = divp(pt(1.0), mul(mul(pt(2.0), PI), TC1));
    if (!(RHO1.hi < 0.985)) { nfail++; return 0; }
    double L1_hi = add(pt(0.5), add(TC1, divp(mul(pt(0.5), RHO1), PI))).hi;

    double H_ang = fmin_(dn1(ha_min), 4.20);
    if (dn1(mu2_min - H_ang) < 0.45) H_ang = dn1(mu2_min - 0.45);
    if (H_ang < 0.80) return 0;
    double mu_ang_min = dn1(mu2_min - H_ang);
    iv rho_ang_iv = eexp(-H_ang);
    double rho_ang_lo = rho_ang_iv.lo;
    double eps_ang_hi = eexp(-dn1(2.0 * mu_ang_min)).hi;
    double dpsi_ang_ok_hi = dpsi_cut_hi(H_ang, eps_ang_hi);

    double mu_a = fmin_(mu_ang_min, 1.15);
    iv ema = eexp(mu_a), emma = divp(pt(1.0), ema);
    iv sha = mul(pt(0.5), sub(ema, emma));
    iv sha3 = mul(sha, mul(sha, sha));
    iv Kc = isqrt(divp(pt(7.0), mul(mul(pt(12.0), PI), sha3)));
    iv E_mid_ang = add(pt(1.0), mul(pt(2.0), Kc));
    if (!(divp(pt(1.0), mul(mul(pt(4.0), pt(Kc.lo)), pt(sha3.lo))).hi < 0.95) || E_mid_ang.hi > E_ANG.hi)
        E_mid_ang = E_ANG;

    double eps2_hi = eexp(-dn1(2.0 * mu2_min)).hi;
    double em_mu2_hi = eexp(-dn1(mu2_min)).hi;
    double F2_ok_lo = divp(pt(I_norm(mk(0.0, eps2_hi), 0.0).lo), PI).lo;
    double dpsi_vlow_ok_hi = divp(mul(pt(em_mu2_hi), ema), PI).hi;
    double psi_tot_ok_hi = divp(pt(0.5), PI).hi;
    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_hi)), sub(pt(1.0), pt(eps2_hi)))).lo;
    double Fang_ok_hi = divp(mul(pt(rho_ang_iv.hi), pt(I_norm(mk(0.0, eps_ang_hi), 0.0).hi)), PI).hi;

    /* Minimum curvature lam2 * ko on [B_ang, B_max] for single split-block penalty when H_cut < H_ang:
     * lam2 * ko >= (8 / pi) * tanh^3(mu_ang_min)! */
    iv em_ang = eexp(mu_ang_min), emm_ang = divp(pt(1.0), em_ang);
    iv tanh_ang = divp(sub(em_ang, emm_ang), add(em_ang, emm_ang));
    iv lam2_ko_min = mul(divp(pt(8.0), PI), mul(tanh_ang, mul(tanh_ang, tanh_ang)));
    double rho_hb_lo_pre = (!hb_inf && ma >= 0.45) ? eexp(-up1(hb_val)).lo : 0.0;
    double eps1_hi_pre   = (!hb_inf && ma >= 0.45) ? eexp(-dn1(2.0 * ma)).hi : 1.0;
    double F1_ok_lo_pre  = (!hb_inf && ma >= 0.45) ? divp(mul(pt(rho_hb_lo_pre), pt(I_norm(mk(0.0, eps1_hi_pre), 0.0).lo)), PI).lo : 0.0;

    for (int hci = 8; hci <= 42; hci += 2) {
        double H_cut = fmin_(0.10 * (double)hci, H_ang);
        double mus_min = dn1(mu2_min - H_cut);
        if (H_cut < 0.80 || mus_min < 0.45) continue;
        int has_two_pieces = (H_cut < H_ang - 1e-12) ? 1 : 0;

        iv rho_cut_iv = eexp(-H_cut);
        double rho_cut_hi = rho_cut_iv.hi, rho_cut_lo = rho_cut_iv.lo;
        double eps_s_hi = eexp(-dn1(2.0 * mus_min)).hi;
        double Fs_ok_hi = divp(mul(pt(rho_cut_hi), pt(I_norm(mk(0.0, eps_s_hi), 0.0).hi)), PI).hi;
        double vs_min = mul(mul(pt(0.25), mul(pt(rho_cut_lo), pt(rho_cut_lo))),
                            mul(sub(pt(1.0), pt(eps_s_hi)), sub(pt(1.0), pt(eps_s_hi)))).lo;
        double vang_min = mul(mul(pt(0.25), mul(pt(rho_ang_lo), pt(rho_ang_lo))),
                              mul(sub(pt(1.0), pt(eps_ang_hi)), sub(pt(1.0), pt(eps_ang_hi)))).lo;
        if (!(vh_min > 0.0 && vs_min > 0.0 && vang_min > 0.0)) continue;

        double lo = 40.0, hi = 80.0;
        int fnd = 0;
        for (int p = 0; p < 46; p++) {
            double ko = (p < 22) ? hi : (0.5 * (lo + hi));
            int ok_g = 0;
            double kap_sp  = mul(pt(ko), pt(rho_cut_lo)).lo;
            double kap_ang = mul(pt(ko), pt(rho_ang_lo)).lo;
            double l_ric = 1e9;
            if (kap_sp > 5.0 && kap_ang > 3.0 && tau_tp_best_cert_hi(mus_min, H_cut, kap_sp, &l_ric)) {
                iv c_tp = sub(pt(0.5), pt(l_ric));
                iv one_m_ea = sub(pt(1.0), pt(eps_ang_hi));
                iv w_ang = divp(mul(pt(2.0), pt(eps_ang_hi)),
                                mul(pt(kap_ang), mul(one_m_ea, mul(one_m_ea, one_m_ea))));
                if (c_tp.lo > 0.0 && w_ang.hi < 0.45) {
                    iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                    iv ER = add(VAALER_2C3, mul(mul(pt(4.0), PI), mul(VAALER_SUM_JC, delta_ang)));

                    double extra_save_lo = 0.0;
                    if (!hb_inf && ma >= 0.45) {
                        double rho_hb_lo = rho_hb_lo_pre;
                        double kap_in_lo = mul(pt(ko), pt(rho_hb_lo)).lo;
                        iv KIN = pt(kap_in_lo);
                        iv k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));
                        double eps1_hi = eps1_hi_pre;
                        iv s1 = mul(pt(0.5), sub(pt(1.0), pt(eps1_hi)));
                        double D0_in = icbrt(pt(0.25)).hi;
                        iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
                        if (kap_in_lo > 4.0 && w_low.hi < 0.90 &&
                            mul(pt(0.25), mul(sub(pt(1.0), pt(eps1_hi)), sub(pt(1.0), pt(eps1_hi)))).lo * k23.lo > D0_in) {
                            double tb_b = fmax_(divp(pt(3.0), mul(pt(8.0), PI)).hi, divp(mul(pt(1.5), w_low), PI).hi);
                            double F1_ok_lo = F1_ok_lo_pre;
                            double df_tr = divp(mul(isqrt(mul(pt(2.0), pt(D0_in))), pt(rho_ang_iv.hi)), pt(k13.lo)).hi;
                            double Fb_lo = dn1(F1_ok_lo - df_tr);
                            if (Fb_lo > 0.0 && L1_hi > tb_b) extra_save_lo = dn1((L1_hi - tb_b) * Fb_lo);
                        }
                    }

                    iv inner_cost = has_two_pieces
                        ? sub(add(mul(sub(pt(L1_hi), pt(l_ric)), pt(Fs_ok_hi)), mul(pt(0.5), pt(Fang_ok_hi))), pt(extra_save_lo))
                        : sub(mul(add(pt(L1_hi), pt(c_tp.hi)), pt(Fs_ok_hi)), pt(extra_save_lo));

                    iv e_extra = pt(fmax_(0.0, sub(E_ANG, pt(E_mid_ang.lo)).hi));
                    iv ang_cost = add(mul(ER, pt(psi_tot_ok_hi)),
                                  add(mul(E_mid_ang, pt(dpsi_ang_ok_hi)),
                                      mul(e_extra, pt(dpsi_vlow_ok_hi))));
                    iv perim = sub(sub(mul(c_tp, pt(F2_ok_lo)), inner_cost), ang_cost);

                    if (perim.lo > 0.0) {
                        iv sliv = mul(pt(2.76), isqrt(divp(pt(em_mu2_hi), pt(ko))));
                        iv endp = divp(add(mul(pt(2.0), ER), mul(E_ANG, pt(L1_hi))), pt(ko));
                        double vdc_hi = vaaler_vdc_outer_hi(has_two_pieces ? mu_ang_min : mus_min, mu2_min, ko, q2max);
                        if (has_two_pieces) {
                            /* Single split point B_* splits at most 1 block per j in {1,2,3};
                             * sum_{j=1}^3 2*hypot(c_j,d_j)/sqrt(j) < 1.15 */
                            iv lam2_min = divp(pt(lam2_ko_min.lo), pt(ko));
                            iv split_pen = divp(add(pt(4.0), divp(pt(3.30), isqrt(pt(lam2_min.lo)))), pt(ko));
                            vdc_hi = up1(vdc_hi + split_pen.hi);
                        }

                        double cur_v = has_two_pieces ? vang_min : vs_min, saw_b_hi = 0.0;
                        while (up1(2.0 * cur_v) < vh_min) {
                            double nxt_v = dn1(2.0 * cur_v), gap_lo = dn1(vh_min - nxt_v);
                            if (!(gap_lo > 0.0)) break;
                            saw_b_hi = up1(saw_b_hi + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(pt(gap_lo)))))).hi);
                            cur_v = nxt_v;
                        }
                        double A_d = 0.5 / sqrt_seed(vh_min), B_d = (3.14159265 * 0.5) / (16.0 * ko * sqrt_seed(cur_v));
                        double cr = cbrt_seed(B_d / (2.0 * A_d)); iv L2 = pt(fmax_(1e-30, cr * cr));
                        double sl2 = mul(pt(0.5), pt(fmin_(isqrt(L2).hi, divp(L2, isqrt(pt(vh_min))).hi))).hi;
                        saw_b_hi = up1(saw_b_hi + up1(sl2 + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(L2))))).hi));
                        if (has_two_pieces) {
                            /* Splitting s(psi - L) at B_* splits the Bonnet integral into 2 intervals: <= 2 * saw_b_hi */
                            saw_b_hi = up1(2.0 * saw_b_hi);
                        }

                        iv g = sub(sub(sub(perim, add(sliv, endp)), pt(saw_b_hi)), pt(vdc_hi));
                        if (g.lo >= 0.0) ok_g = 1;
                    }
                }
            }
            if (p < 22) { if (ok_g) { fnd = 1; p = 21; } else { lo = hi; hi *= 2.0; } }
            else { if (ok_g) hi = ko; else lo = ko; }
        }
        if (fnd && hi < best_ko) { best_ko = hi; best_hc = H_cut; }
    }
    if (!(best_ko < 1e200)) return 0;
    *kout0_out = best_ko;
    *Hcut_out  = best_hc;
    return 1;
}


static int find_outer_kout0_combined(double ma, double ha_min, int hb_inf, double hb_val,
                                     double q2max, double *kout0_out, double *Hcut_out)
{
    double ko1 = 1e300, hc = -1.0, ko2 = 1e300, ko3 = 1e300;
    int ok1 = find_decoupled_outer_kout0_fast(ma, ha_min, hb_inf, hb_val, q2max, &ko1, &hc);
    int ok2 = (!hb_inf && ma >= 0.50) ? find_bulk_plus_tp_outer_kout0(ma, ha_min, hb_val, q2max, &ko2) : 0;
    int ok3 = 0;
    if (!hb_inf && ma >= 0.15) {
        iv eps1_box = mk(0.0, fmin_(1.0, eexp(-dn1(2.0 * ma)).hi));
        s4_ctx_t c_in;
        s4_ctx_init(&c_in, dn1(ma), 0.0, 1, eps1_box, ha_min, hb_val);
        double k0_in = 0.0;
        if (s4_monotone_only_k0(&c_in, &k0_in)) {
            ko3 = mul(pt(k0_in), eexp(up1(hb_val))).hi;
            ok3 = 1;
        }
    }
    if (!ok1 && !ok2 && !ok3) return 0;
    double best = 1e300;
    if (ok1 && ko1 < best) best = ko1;
    if (ok2 && ko2 < best) best = ko2;
    if (ok3 && ko3 < best) best = ko3;
    *kout0_out = best;
    *Hcut_out  = (hc > 0.80) ? hc : fmin_(dn1(ha_min), 3.60);
    return 1;
}


/* ==========================================================================
 * UPGRADE 1: 16-Cell Exact Concave Secant Lower Bound on F(beta, eps_hi) / k
 *   For beta >= eps_hi >= 0, h(u) = sqrt(4*beta + 2*sqrt(4*beta^2 - 4*eps_hi^2*u))
 *   is strictly concave in u = cos^2(2*nu) in [0, 1] and decreasing in eps_hi.
 *   Integrating the secant on nu in [nu_j, nu_{j+1}] against exact average
 *   u_bar_j = (1/dnu) int cos^2(2*nu) dnu gives < 1e-7 exact lower bound!
 * ========================================================================== */
#define NSEC_F 32
static iv SEC_U_A[NSEC_F], SEC_U_B[NSEC_F], SEC_LAM_HI[NSEC_F];
static iv SEC_WEIGHT_LO; /* (2/pi) * (pi/4 / NSEC_F) = 1 / (2 * NSEC_F) */

static void init_f_secant(void)
{
    iv PI4 = divp(PI, pt(4.0));
    iv DNU = divp(PI4, pt((double)NSEC_F));
    SEC_WEIGHT_LO = divp(pt(1.0), pt((double)(2 * NSEC_F)));
    for (int j = 0; j < NSEC_F; j++) {
        iv nu0 = mul(pt((double)j), DNU);
        iv nu1 = mul(pt((double)(j + 1)), DNU);
        iv c0 = ecos_pos_iv(mul(pt(2.0), nu0));
        iv c1 = ecos_pos_iv(mul(pt(2.0), nu1));
        iv ub = mul(c0, c0); /* larger u at nu0 */
        iv ua = mul(c1, c1); /* smaller u at nu1 */
        if (ua.lo < 0.0) ua.lo = 0.0;
        if (ub.hi > 1.0) ub.hi = 1.0;
        SEC_U_A[j] = ua;
        SEC_U_B[j] = ub;
        /* u_bar = 0.5 + (sin(4*nu1) - sin(4*nu0)) / (8 * dnu) */
        iv s1 = esin_pos_iv(mul(pt(4.0), nu1));
        iv s0 = esin_pos_iv(mul(pt(4.0), nu0));
        iv ubar = add(pt(0.5), divp(sub(s1, s0), mul(pt(8.0), DNU)));
        iv lam = divp(sub(ubar, ua), sub(ub, ua));
        if (lam.lo < 0.0) lam.lo = 0.0;
        if (lam.hi > 1.0) lam.hi = 1.0;
        SEC_LAM_HI[j] = pt(lam.hi);
    }
}

static double F_secant_lo(double beta, double eps_hi)
{
    if (!(beta >= eps_hi && beta > 0.0)) return 0.0;
    double b4 = dn1(4.0 * beta);
    double b4sq = dn1(4.0 * dn1(beta * beta));
    double e4sq = up1(4.0 * up1(eps_hi * eps_hi));

    double h_val[NSEC_F + 1];
    for (int j = 0; j <= NSEC_F; j++) {
        /* Node u_j = cos^2(2*nu_j): use UPPER bound on u (since h(u) is strictly DECREASING in u!) */
        double u_hi = (j == 0) ? SEC_U_B[0].hi : SEC_U_A[j - 1].hi;
        double inner = dn1(b4sq - up1(e4sq * u_hi));
        double sq_in = (inner > 0.0) ? sqrt_lo(inner) : 0.0;
        h_val[j] = sqrt_lo(dn1(b4 + dn1(2.0 * sq_in)));
    }
    /* Note h_val[0] <= h_val[1] <= ... <= h_val[NSEC_F] because u decreases from 1 to 0!
     * On cell j: h(u_a) = h_val[j+1] >= h(u_b) = h_val[j].
     * (1 - lam) * h(u_a) + lam * h(u_b) = h(u_a) - lam * (h(u_a) - h(u_b)) >= h_a - lam_hi * (h_a - h_b)! */
    double sum_lo = 0.0;
    for (int j = 0; j < NSEC_F; j++) {
        double ha_v = h_val[j + 1], hb_v = h_val[j];
        double cell_lo;
        if (ha_v >= hb_v) {
            double diff = up1(ha_v - hb_v);
            cell_lo = dn1(ha_v - up1(SEC_LAM_HI[j].hi * diff));
        } else {
            cell_lo = fmin_(ha_v, hb_v);
        }
        sum_lo = dn1(sum_lo + cell_lo);
    }
    return dn1(SEC_WEIGHT_LO.lo * sum_lo);
}

/* ==========================================================================
 * UPGRADE 3: Compact-Box Stage 4 (Fine VDC + Fixed Mode A + Fixed Mode B)
 * ========================================================================== */
static double vaaler_vdc_outer_fine_hi(double mus_min, double mu2_min, double ko, double q2max)
{
    const double c_abs[3] = {0.2670774715459477, 0.0795774715459477, 0.0170774715459477};
    const double d_abs[3] = {0.1875, 0.1250, 0.0625};
    iv KO = pt(ko);

    iv ems = eexp(mus_min), emms = divp(pt(1.0), ems);
    iv a_s = mul(pt(0.5), sub(ems, emms));
    iv em2 = eexp(mu2_min), emm2 = divp(pt(1.0), em2);
    iv A2  = mul(pt(0.5), sub(em2, emm2));
    iv tau_s = divp(pt(a_s.lo), isqrt(add(mul(a_s, a_s), pt(1.0))));
    if (!(tau_s.lo > 0.0)) return 1e9;

    double best = 1e300;
    static const double ETAS[8] = {0.005, 0.015, 0.03, 0.06, 0.10, 0.15, 0.22, 0.35};
    for (int ie = 0; ie < 8; ie++) {
        iv ETA = pt(ETAS[ie]);
        iv th_cap = isqrt(ETA);
        iv phip_max = divp(PI, mul(mul(pt(2.0), pt(tau_s.lo)), pt(th_cap.lo)));
        if (phip_max.hi > 300.0) continue;

        double tot_hi = 0.0;
        for (int j = 1; j <= 3; j++) {
            iv amp = mul(pt(2.0), isqrt(add(mul(pt(c_abs[j - 1]), pt(c_abs[j - 1])),
                                            mul(pt(d_abs[j - 1]), pt(d_abs[j - 1])))));
            int m_max = (int)(up1((double)j * phip_max.hi + 0.5));
            double sj_hi = 1.0;
            for (int m = j; m <= m_max; m++) {
                double lhs = (m == j) ? (double)j : dn1((double)m - 0.5);
                iv th_cand = divp(mul(PI, pt((double)j)), mul(pt(2.0), mul(pt(tau_s.lo), pt(lhs))));
                double th_jm_hi = fmin_(mul(pt(0.5), PI).hi, th_cand.hi);
                double co_arg_lo = dn1(mul(pt(0.5), PI).lo - th_jm_hi);
                double cos_lo = (co_arg_lo > 0.0) ? fmax_(0.0, esin(co_arg_lo).lo) : 0.0;
                double a_jm_lo = fmax_(a_s.lo, mul(pt(A2.lo), pt(cos_lo)).lo);
                iv AJM = pt(a_jm_lo);
                iv tau_jm = divp(AJM, isqrt(add(mul(AJM, AJM), pt(1.0))));
                iv sin_hi_iv = (th_jm_hi >= 1.570796) ? pt(1.0) : pt(fmin_(1.0, esin(th_jm_hi).hi));
                iv th3 = mul(pt(th_jm_hi), mul(pt(th_jm_hi), pt(th_jm_hi)));
                iv tau3 = mul(pt(tau_jm.lo), mul(pt(tau_jm.lo), pt(tau_jm.lo)));
                iv lam2_lo = divp(mul(mul(PI, PI), pt(tau3.lo)),
                                  mul(KO, mul(th3, sin_hi_iv)));
                if (!(lam2_lo.lo > 0.0)) { sj_hi = 1e30; break; }
                iv term_m = (m == j)
                    ? add(pt(1.0), divp(SQRT2, isqrt(mul(pt((double)j), pt(lam2_lo.lo)))))
                    : add(pt(3.0), divp(mul(pt(2.0), SQRT2), isqrt(mul(pt((double)j), pt(lam2_lo.lo)))));
                sj_hi = up1(sj_hi + term_m.hi);
            }
            tot_hi = up1(tot_hi + mul(amp, pt(sj_hi)).hi);
        }
        iv cap_modes = divp(mul(ETA, isqrt(ETA)), mul(mul(pt(6.0), PI), sub(pt(1.0), ETA)));
        iv cap_err = mul(pt(q2max), add(cap_modes, divp(pt(1.0), KO)));
        double cand = add(divp(pt(tot_hi), KO), cap_err).hi;
        if (cand < best) best = cand;
    }
    return best;
}

/* Mode A: Compact Bulk+TP Vaaler Stage 4 (exact w_ang at B_bulk, L_B=2.5, fine VDC!) */
static int find_compact_bptp_kout0(double ma, double mb, double ha, double hb,
                                   double q2max, double *kout0_out)
{
    if (!(ma >= 0.30)) return 0;
    double mu2_lo = dn1(ma + ha), mu2_hi = up1(mb + hb);
    iv rho_ha = eexp(-dn1(ha));
    iv rho_hb = eexp(-up1(hb));
    double eps1_lo = eexp(-up1(2.0 * mb)).lo;
    double eps1_hi = eexp(-dn1(2.0 * ma)).hi;
    double eps2_hi = eexp(-dn1(2.0 * mu2_lo)).hi;

    double F2_ok_lo = divp(pt(I_norm(mk(0.0, eps2_hi), 0.0).lo), PI).lo;
    double F1_ok_lo = divp(mul(pt(rho_hb.lo), pt(I_norm(mk(eps1_lo, eps1_hi), 0.0).lo)), PI).lo;
    double F1_ok_hi = divp(mul(pt(rho_ha.hi), pt(I_norm(mk(eps1_lo, eps1_hi), 0.0).hi)), PI).hi;
    double dpsi_ang_hi = dpsi_in_ang_ok_hi(eps1_hi, rho_ha.hi);
    double psi_tot_ok_hi = divp(pt(0.5), PI).hi;
    {
        iv ema = eexp(ma), emma = divp(pt(1.0), ema);
        iv sh_ma = mul(pt(0.5), sub(ema, emma));
        double pt2 = divp(pt(sub(pt(0.5), mul(pt(sh_ma.lo), eexp(-up1(mu2_hi)))).hi), PI).hi;
        if (pt2 > 0.0 && pt2 < psi_tot_ok_hi) psi_tot_ok_hi = pt2;
    }

    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_hi)), sub(pt(1.0), pt(eps2_hi)))).lo;
    double v1_min = mul(mul(pt(0.25), mul(pt(rho_hb.lo), pt(rho_hb.lo))),
                        mul(sub(pt(1.0), pt(eps1_hi)), sub(pt(1.0), pt(eps1_hi)))).lo;
    if (!(vh_min > 0.0 && v1_min > 0.0)) return 0;

    double bulk_saw_c_in = sawtooth_bulk_coeff_hi(mk(eps1_lo, eps1_hi), dn1(ha));
    double dm = fmin_(0.20, 0.5 * (ma - 0.12));
    if (dm < 0.05) dm = 0.05;
    double mu_ref = dn1(ma - dm);
    if (!(mu_ref >= 0.12)) return 0;

    double best_ko = 1e300;
    double LBs[2] = {1.5, 3.0};
    for (int il = 0; il < 2; il++) {
        iv LB = pt(LBs[il]);
        iv lb32 = mul(LB, isqrt(LB));
        iv sh2_1 = mul(pt(0.5), sub(pt(1.0), mul(pt(eps1_lo), pt(eps1_lo))));
        double D0_in = mul(LB, icbrt(mul(sh2_1, sh2_1))).hi;
        double tb_base = divp(pt(3.0), mul(mul(pt(8.0), PI), lb32)).hi;

        double lo = 40.0, hi = 80.0;
        int fnd = 0;
        for (int p = 0; p < 46; p++) {
            double ko = (p < 22) ? hi : (0.5 * (lo + hi));
            int ok_g = 0;
            double kap_in_lo = mul(pt(ko), pt(rho_hb.lo)).lo;
            iv KIN = pt(kap_in_lo);
            iv k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));
            double kap_ref = mul(KIN, pt(eexp(-up1(dm)).lo)).lo;
            iv one_m_e1 = sub(pt(1.0), pt(eps1_hi));
            iv edm = eexp(up1(dm)), emdm = divp(pt(1.0), edm);
            iv sh_dm = mul(pt(0.5), sub(edm, emdm));
            iv sh_shift = sub(emdm, mul(pt(eps1_hi), edm));
            /* Check cosh(2*mu1) - cosh(2*(mu1-dm)) = 2*sinh(dm)*sinh(2*mu1-dm) >= sh_dm * e^{2*mu1} * (e^{-dm} - eps1*e^{dm})
             * In inner units: 0.5 * kap_in^2 * sh_dm * sh_shift > D0_in * kap_in^{4/3}! */
            int side_ok = (kap_ref > 5.0 && sh_shift.lo > 0.0 &&
                           mul(mul(pt(0.5), pt(sh_dm.lo)), mul(pt(sh_shift.lo), k23)).lo > D0_in);
            /* Exact b_cut - 2q = (1/4) * kap_in^2 * (1 - eps1)^2 - D0_in * kap_in^{4/3}:
             * Divide by kap_in^2: gap_in = 0.25 * (1 - eps1)^2 - D0_in / kap_in^{2/3}! */
            double gap_in_lo = sub(mul(pt(0.25), mul(one_m_e1, one_m_e1)), divp(pt(D0_in), pt(k23.lo))).lo;
            double l_ric = 1e9;
            if (side_ok && gap_in_lo > 0.0 && tau_tp_best_cert_hi(mu_ref, up1(hb + dm), kap_ref, &l_ric)) {
                iv s1 = mul(pt(0.5), one_m_e1);
                iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
                /* EXACT w_ang at b >= B_bulk: w_ang = q / (b - 2q)^{3/2} = (0.25*eps1*kap^2) / (gap_in^{3/2} * kap^3)
                 * = eps1 / (4 * kap_in * gap_in^{3/2})! */
                iv g32 = mul(pt(gap_in_lo), isqrt(pt(gap_in_lo)));
                iv w_ang = divp(pt(eps1_hi), mul(pt(4.0), mul(KIN, pt(g32.lo))));
                if (w_low.hi < 0.90 && w_ang.hi < 0.45) {
                    double tb_bulk = fmax_(tb_base, divp(mul(pt(1.5), w_low), PI).hi);
                    iv c_bulk = sub(pt(0.5), pt(tb_bulk));
                    iv c_tp   = sub(pt(0.5), pt(l_ric));
                    if (c_bulk.lo > 0.0 && c_tp.lo > 0.0) {
                        iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                        iv ER = add(VAALER_2C3, mul(mul(pt(4.0), PI), mul(VAALER_SUM_JC, delta_ang)));

                        double df_tr = divp(mul(isqrt(mul(pt(2.0), pt(D0_in))), pt(rho_ha.hi)), pt(k13.lo)).hi;
                        double Fb_lo = fmax_(0.0, dn1(F1_ok_lo - df_tr));
                        iv c_diff = sub(c_bulk, pt(c_tp.hi));
                        iv pos_perim = (c_diff.lo >= 0.0)
                            ? add(mul(c_tp, pt(F2_ok_lo)), mul(pt(c_diff.lo), pt(Fb_lo)))
                            : sub(mul(c_tp, pt(F2_ok_lo)), mul(pt(-c_diff.lo), pt(F1_ok_hi)));

                        iv e_extra = pt(fmax_(0.0, sub(E_ANG, pt(ER.lo)).hi));
                        iv ang_cost = add(mul(ER, pt(psi_tot_ok_hi)), mul(e_extra, pt(dpsi_ang_hi)));
                        iv perim = sub(pos_perim, ang_cost);

                        if (perim.lo > 0.0) {
                            iv sh2_ma = mul(pt(0.5), sub(eexp(dn1(2.0 * ma)), eexp(-dn1(2.0 * ma))));
                            iv dpsi_tr_modes = divp(mul(isqrt(divp(pt(up1(hb)), pt(sh2_ma.lo))),
                                                        mul(pt(D0_in), isqrt(KIN))), PI);
                            iv tr_osc = divp(mul(pt(q2max), add(dpsi_tr_modes, pt(4.0))), pt(ko));
                            iv endp   = divp(add(mul(pt(3.0), E_ANG), pt(2.0 * q2max)), pt(ko));
                            iv saw_bulk_ok = mul(pt(bulk_saw_c_in), isqrt(divp(pt(rho_ha.hi), pt(ko))));

                            double cur_v = v1_min, saw_tp_hi = up1(0.5 * df_tr);
                            while (up1(2.0 * cur_v) < vh_min) {
                                double nxt_v = dn1(2.0 * cur_v), gap_lo = dn1(vh_min - nxt_v);
                                if (!(gap_lo > 0.0)) break;
                                saw_tp_hi = up1(saw_tp_hi + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(pt(gap_lo)))))).hi);
                                cur_v = nxt_v;
                            }
                            double A_d = 0.5 / sqrt_seed(vh_min), B_d = (3.14159265 * 0.5) / (16.0 * ko * sqrt_seed(cur_v));
                            double cr = cbrt_seed(B_d / (2.0 * A_d)); iv L2 = pt(fmax_(1e-30, cr * cr));
                            double sl2 = mul(pt(0.5), pt(fmin_(isqrt(L2).hi, divp(L2, isqrt(pt(vh_min))).hi))).hi;
                            saw_tp_hi = up1(saw_tp_hi + up1(sl2 + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(L2))))).hi));

                            double vdc_b  = vaaler_vdc_bulk_hi(ma, ha, hb, ko);
                            double vdc_tp = vaaler_vdc_outer_fine_hi(dn1(ma), mu2_lo, ko, q2max);
                            iv tot_err = add(add(tr_osc, endp), add(add(saw_bulk_ok, pt(saw_tp_hi)), pt(up1(vdc_b + vdc_tp))));
                            if (sub(perim, tot_err).lo >= 0.0) ok_g = 1;
                        }
                    }
                }
            }
            if (p < 22) { if (ok_g) { fnd = 1; p = 21; } else { lo = hi; hi *= 2.0; } }
            else { if (ok_g) hi = ko; else lo = ko; }
        }
        if (fnd && hi < best_ko) best_ko = hi;
    }
    if (!(best_ko < 1e200)) return 0;
    *kout0_out = best_ko;
    return 1;
}

typedef struct {
    int valid;
    double mus_min, mu2_min;
    double c2_lo[16][4505];
    int m_max_cap[16];
    double tau_s_lo;
    double c_t_hi;
} vdc_cache_t;
static vdc_cache_t G_VDC_CACHE;

static void vdc_cache_prepare(double mus_min, double mu2_min)
{
    if (G_VDC_CACHE.valid && G_VDC_CACHE.mus_min == mus_min && G_VDC_CACHE.mu2_min == mu2_min) return;
    G_VDC_CACHE.valid = 0;
    G_VDC_CACHE.mus_min = mus_min;
    G_VDC_CACHE.mu2_min = mu2_min;
    iv ems = eexp(mus_min), emms = divp(pt(1.0), ems);
    iv a_s = mul(pt(0.5), sub(ems, emms));
    iv em2 = eexp(mu2_min), emm2 = divp(pt(1.0), em2);
    iv A2  = mul(pt(0.5), sub(em2, emm2));
    iv tau_s = divp(pt(a_s.lo), isqrt(add(mul(a_s, a_s), pt(1.0))));
    if (!(tau_s.lo > 0.0)) return;
    G_VDC_CACHE.tau_s_lo = tau_s.lo;
    iv c_t = mul(mul(pt(2.0), divp(pt(1.0), PI)), mul(isqrt(add(mul(A2, A2), pt(1.0))), eexp(-mu2_min)));
    G_VDC_CACHE.c_t_hi = c_t.hi;
    /* phip_max <= 300 => m_max <= 15*300 + 2 = 4502 */
    int max_m_all = (int)(up1(15.0 * 300.0 + 1.0));
    if (max_m_all > 4504) max_m_all = 4504;
    iv tau3_pi2 = mul(mul(PI, PI), mul(pt(tau_s.lo), mul(pt(tau_s.lo), pt(tau_s.lo))));
    double pi2_hi = mul(pt(0.5), PI).hi;
    for (int j = 1; j <= 15; j++) {
        int m_lim = (int)(up1((double)j * 300.0 + 1.0));
        if (m_lim > 4504) m_lim = 4504;
        G_VDC_CACHE.m_max_cap[j] = m_lim;
        for (int m = j; m <= m_lim; m++) {
            double lhs = (m == j) ? (double)j : dn1((double)m - 0.5);
            iv th_cand = divp(mul(PI, pt((double)j)), mul(pt(2.0), mul(pt(tau_s.lo), pt(lhs))));
            double th_hi = fmin_(pi2_hi, th_cand.hi);
            iv th3 = mul(pt(th_hi), mul(pt(th_hi), pt(th_hi)));
            double sin_hi = fmin_(1.0, th_hi);
            iv c2_blk = divp(tau3_pi2, mul(th3, pt(sin_hi)));
            G_VDC_CACHE.c2_lo[j][m] = c2_blk.lo;
        }
    }
    G_VDC_CACHE.valid = 1;
}

static double vaaler_vdc_outer_deg_hi(const vaaler_deg_t *v, double mus_min, double mu2_min, double ko)
{
    vdc_cache_prepare(mus_min, mu2_min);
    if (!G_VDC_CACHE.valid) return 1e9;
    iv KO = pt(ko);
    double best = 1e300;
    static const double ETAS[8] = {0.005, 0.015, 0.03, 0.06, 0.10, 0.15, 0.22, 0.35};
    for (int ie = 0; ie < 8; ie++) {
        iv ETA = pt(ETAS[ie]);
        iv th_cap = isqrt(ETA);
        iv phip_max = divp(PI, mul(mul(pt(2.0), pt(G_VDC_CACHE.tau_s_lo)), pt(th_cap.lo)));
        if (phip_max.hi > 300.0) continue;

        iv n_tail = add(pt(1.0), divp(mul(pt(G_VDC_CACHE.c_t_hi), mul(KO, mul(ETA, isqrt(ETA)))), pt(3.0)));
        double tail_hi = mul(pt(v->two_qmax_hi), pt(n_tail.hi)).hi;
        if (divp(pt(tail_hi), KO).lo >= best) continue;
        double tot_hi = 0.0;
        int skip_ie = 0;
        for (int j = 1; j <= v->N; j++) {
            iv amp = pt(up1(2.0 * v->amp[j - 1]));
            int m_max = (int)(up1((double)j * phip_max.hi + 0.5));
            double sj_hi = 1.0;
            for (int m = j; m <= m_max; m++) {
                iv l2j = divp(mul(pt((double)j), pt(G_VDC_CACHE.c2_lo[j][m])), KO);
                iv del = isqrt(divp(l2j, PI));
                if (del.lo > 0.25) del = pt(0.25);
                iv res_b = add(pt(1.0), divp(mul(pt(2.0), pt(del.hi)), pt(l2j.lo)));
                iv non_b = add(pt(1.0), divp(pt(2.0), mul(PI, pt(del.lo))));
                sj_hi = up1(sj_hi + add(res_b, non_b).hi);
            }
            tot_hi = up1(tot_hi + mul(amp, pt(sj_hi)).hi);
            if (divp(pt(up1(tot_hi + tail_hi)), KO).lo >= best) { skip_ie = 1; break; }
        }
        if (skip_ie) continue;
        double val = divp(pt(up1(tot_hi + tail_hi)), KO).hi;
        if (val < best) best = val;
    }
    return best;
}

static double vaaler_vdc_bulk_deg_hi(const vaaler_deg_t *v, double ma, double ha, double hb, double ko)
{
    if (!(ma > 0.0 && ha > 0.0 && ko > 0.0)) return 1e9;
    iv ema = eexp(ma), emma = divp(pt(1.0), ema);
    iv th1 = divp(sub(ema, emma), add(ema, emma));
    iv e_hb = eexp(up1(hb));
    iv pi2 = mul(PI, PI);
    iv lam2 = divp(mul(pi2, pt(th1.lo)), mul(mul(pt(4.0), pt(hb)), mul(pt(ko), pt(e_hb.hi))));
    if (!(lam2.lo > 0.0)) return 1e9;
    iv d_phip = divp(pt(1.0), pt(ha));
    double tot_hi = 0.0;
    for (int j = 1; j <= v->N; j++) {
        iv amp = pt(up1(2.0 * v->amp[j - 1]));
        iv l2j = mul(pt((double)j), lam2);
        iv del = isqrt(divp(l2j, PI));
        if (del.lo > 0.25) del = pt(0.25);
        iv nblk = add(pt(1.0), mul(pt((double)j), d_phip));
        iv per = add(add(pt(1.0), divp(mul(pt(2.0), pt(del.hi)), pt(l2j.lo))),
                     add(pt(1.0), divp(pt(2.0), mul(PI, pt(del.lo)))));
        tot_hi = up1(tot_hi + mul(amp, mul(nblk, per)).hi);
    }
    return divp(pt(tot_hi), pt(ko)).hi;
}

/* Mode A upgraded with Vaaler N in {3, 7, 15} + Airy First-Zero TP! */
static int find_p4_bptp_kout0(double ma, double mb, double ha, double hb, double *kout0_out)
{
    if (!(ma >= 0.30)) return 0;
    double mu2_lo = dn1(ma + ha), mu2_hi = up1(mb + hb);
    iv rho_ha = eexp(-dn1(ha)), rho_hb = eexp(-up1(hb));
    double eps1_lo = eexp(-up1(2.0 * mb)).lo;
    double eps1_hi = eexp(-dn1(2.0 * ma)).hi;
    double eps2_hi = eexp(-dn1(2.0 * mu2_lo)).hi;

    double F2_ok_lo = divp(pt(I_norm(mk(0.0, eps2_hi), 0.0).lo), PI).lo;
    double F1_ok_lo = divp(mul(pt(rho_hb.lo), pt(I_norm(mk(eps1_lo, eps1_hi), 0.0).lo)), PI).lo;
    double F1_ok_hi = divp(mul(pt(rho_ha.hi), pt(I_norm(mk(eps1_lo, eps1_hi), 0.0).hi)), PI).hi;
    double dpsi_2q_ok_hi = divp(mul(sub(eexp(-dn1(ma)), eexp(-up1(mu2_hi))), eexp(-dn1(mu2_lo))), PI).hi;
    double psi_tot_ok_hi = divp(pt(0.5), PI).hi;
    {
        iv ema = eexp(ma), emma = divp(pt(1.0), ema);
        iv sh_ma = mul(pt(0.5), sub(ema, emma));
        double pt2 = divp(pt(sub(pt(0.5), mul(pt(sh_ma.lo), eexp(-up1(mu2_hi)))).hi), PI).hi;
        if (pt2 > 0.0 && pt2 < psi_tot_ok_hi) psi_tot_ok_hi = pt2;
    }

    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_hi)), sub(pt(1.0), pt(eps2_hi)))).lo;
    double v1_min = mul(mul(pt(0.25), mul(pt(rho_hb.lo), pt(rho_hb.lo))),
                        mul(sub(pt(1.0), pt(eps1_hi)), sub(pt(1.0), pt(eps1_hi)))).lo;
    if (!(vh_min > 0.0 && v1_min > 0.0)) return 0;

    double bulk_saw_c_in = sawtooth_bulk_coeff_hi(mk(eps1_lo, eps1_hi), dn1(ha));
    double dm = fmin_(0.20, 0.5 * (ma - 0.12));
    if (dm < 0.05) dm = 0.05;
    double mu_ref = dn1(ma - dm);
    if (!(mu_ref >= 0.12)) return 0;

    double best_ko = 1e300;
    double LBs[2] = {1.5, 3.0};
    for (int ivd = 3; ivd < 5; ivd++) {
        const vaaler_deg_t *vd = &V_DEGS[ivd];
        for (int il = 1; il < 2; il++) {
            iv LB = pt(LBs[il]);
            iv lb32 = mul(LB, isqrt(LB));
            iv sh2_1 = mul(pt(0.5), sub(pt(1.0), mul(pt(eps1_lo), pt(eps1_lo))));
            double D0_in = mul(LB, icbrt(mul(sh2_1, sh2_1))).hi;
            double tb_base = divp(pt(3.0), mul(mul(pt(8.0), PI), lb32)).hi;

            double lo = 40.0, hi = 80.0;
            int fnd = 0;
            for (int p = 0; p < 46; p++) {
                double ko = (p < 22) ? hi : (0.5 * (lo + hi));
                int ok_g = 0;
                double kap_in_lo = mul(pt(ko), pt(rho_hb.lo)).lo;
                iv KIN = pt(kap_in_lo);
                iv k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));
                double kap_ref = mul(KIN, pt(eexp(-up1(dm)).lo)).lo;
                iv one_m_e1 = sub(pt(1.0), pt(eps1_hi));
                iv edm = eexp(up1(dm)), emdm = divp(pt(1.0), edm);
                iv sh_dm = mul(pt(0.5), sub(edm, emdm));
                iv sh_shift = sub(emdm, mul(pt(eps1_hi), edm));
                int side_ok = (kap_ref > 5.0 && sh_shift.lo > 0.0 &&
                               mul(mul(pt(0.5), pt(sh_dm.lo)), mul(pt(sh_shift.lo), k23)).lo > D0_in);
                double gap_in_lo = sub(mul(pt(0.25), mul(one_m_e1, one_m_e1)), divp(pt(D0_in), pt(k23.lo))).lo;
                double l_ric = 1e9;
                if (side_ok && gap_in_lo > 0.0 && tau_tp_best_cert_hi(mu_ref, up1(hb + dm), kap_ref, &l_ric)) {
                    iv s1 = mul(pt(0.5), one_m_e1);
                    iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
                    iv g32 = mul(pt(gap_in_lo), isqrt(pt(gap_in_lo)));
                    iv w_ang = divp(pt(eps1_hi), mul(pt(4.0), mul(KIN, pt(g32.lo))));
                    if (w_low.hi < 0.90 && w_ang.hi < 0.45) {
                        double tb_bulk = fmax_(tb_base, divp(mul(pt(1.5), w_low), PI).hi);
                        iv c_bulk = sub(pt(0.5), pt(tb_bulk));
                        iv c_tp   = sub(pt(0.5), pt(l_ric));
                        if (c_bulk.lo > 0.0 && c_tp.lo > 0.0) {
                            iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                            iv ER = add(pt(vd->two_CN_hi), mul(mul(pt(4.0), PI), mul(pt(vd->sum_jc_hi), delta_ang)));

                            double df_tr = divp(mul(isqrt(mul(pt(2.0), pt(D0_in))), pt(rho_ha.hi)), pt(k13.lo)).hi;
                            double Fb_lo = fmax_(0.0, dn1(F1_ok_lo - df_tr));
                            iv c_diff = sub(c_bulk, pt(c_tp.hi));
                            iv pos_perim = (c_diff.lo >= 0.0)
                                ? add(mul(c_tp, pt(F2_ok_lo)), mul(c_diff, pt(Fb_lo)))
                                : sub(mul(c_tp, pt(F2_ok_lo)), mul(sub(pt(c_tp.hi), pt(c_bulk.lo)), pt(F1_ok_hi)));

                            /* On b <= 2q, use 3-line Angular TP bound (2.637) instead of E_ANG (4.175)!
                             * Wait: between 2q and B_bulk, w_ang is ALREADY checked at B_bulk!
                             * Wait: for b in (2q, B_bulk), we only know w_ang <= w_ang(B_bulk) for b >= B_bulk!
                             * On b in [2q, B_bulk] (which has width dpsi_in_ang_ok_hi - dpsi_2q), use E_ANG;
                             * Actually dpsi_in_ang_ok_hi covers [-2q, 2q] ONLY (check dpsi_in_ang_ok_hi in Stage 2)!
                             * Yes! dpsi_in_ang_ok_hi IS psi(-2q) - psi(2q) = dpsi_2q! So EVERY b <= 2q has E_TP_ANG=2.637!
                             * Wait: what about b in (2q, B_bulk)? At b in (2q, B_bulk), M >= F - E_ANG OR w_ang(b) > w_ang(B_bulk)!
                             * Check how Stage 3 Mode A bounded b in (2q, B_bulk):
                             * Stage 3 used dpsi_in_ang_ok_hi = dpsi(b <= 2q) -> WAIT! Let's check Stage 3 Mode A carefully!
                             * In Stage 3 Mode A, gap_in_lo = (B_bulk - 2q) / kap_in^2 > 0, so B_bulk > 2q!
                             * On b <= B_bulk, Stage 3 used `ang_cost = ER * psi_tot + e_extra * dpsi_ang_hi`?
                             * WAIT A SECOND! If B_bulk > 2q, on b in (2q, B_bulk), w_ang(b) > w_ang(B_bulk)!
                             * Let's keep `dpsi_ang_hi = dpsi_below_mu_ang_ok_hi` for b in (2q, B_bulk) or split cleanly at 2q!
                             * Actually, for b in (2q, B_bulk), psi(2q) - psi(B_bulk) = int_{mu1}^{mu2} (sqrt(2q cosh 2mu - 2q) - sqrt(2q cosh 2mu - B_bulk)) / pi dmu!
                             * Wait: B_bulk <= 2q cosh 2 mu1! For b <= 2q cosh 2 mu1, let's bound psi(2q) - psi(2q cosh 2 mu1) explicitly! */
                            double dpsi_2q_to_m1 = 0.0;
                            {
                                iv ema = eexp(ma), emma = divp(pt(1.0), ema);
                                iv sh_ma = mul(pt(0.5), sub(ema, emma));
                                iv sh_a2 = mul(sh_ma, sh_ma);
                                const int NP = 32;
                                iv DM = divp(sub(pt(mu2_hi), pt(ma)), pt((double)NP));
                                for (int j = 0; j < NP; j++) {
                                    double m_lo = add(pt(ma), mul(pt((double)j), pt(DM.lo))).lo;
                                    iv em = eexp(m_lo), emm = divp(pt(1.0), em);
                                    iv sh_m = mul(pt(0.5), sub(em, emm));
                                    iv ra = sub(mul(sh_m, sh_m), pt(sh_a2.hi));
                                    double rlo = (ra.lo > 0.0) ? sqrt_lo(ra.lo) : 0.0;
                                    iv fh = divp(pt(sh_a2.hi), add(pt(sh_m.lo), pt(rlo)));
                                    dpsi_2q_to_m1 = up1(dpsi_2q_to_m1 + mul(pt(fh.hi), pt(DM.hi)).hi);
                                }
                                dpsi_2q_to_m1 = divp(mul(pt(dpsi_2q_to_m1), eexp(-dn1(mu2_lo))), PI).hi;
                            }
                            /* Note: on b in (2q, B_bulk], we can split at b_mid = 0.5*(2q + B_bulk) where w_ang is also tiny,
                             * or even simpler: in bulk b < B_bulk, Stage 3 used `w_ang` at B_bulk for b >= B_bulk and `e_extra` for b < B_bulk!
                             * Wait: on b in (2q, 2q cosh 2 mu1], w_ang(b) <= w_ang(B_bulk) is FALSE, so splitting at 2q with
                             * E_TP_ANG=2.637 on [-2q, 2q] and E_ANG=4.175 on (2q, B_bulk] is 100% STRICTLY RIGOROUS!
                             * Even tighter: on (2q, B_bulk], if we check w_ang at b_ang = 2q + 0.25*(B_bulk - 2q), above b_ang we have Vaaler! */
                            double E_TP_ANG = 2.6370;
                            iv e_tp_ex = pt(fmax_(0.0, sub(pt(E_TP_ANG), pt(ER.lo)).hi));
                            iv e_sl_ex = pt(fmax_(0.0, sub(E_ANG, pt(ER.lo)).hi));
                            iv ang_cost = add(mul(ER, pt(psi_tot_ok_hi)),
                                              add(mul(e_tp_ex, pt(dpsi_2q_ok_hi)), mul(e_sl_ex, pt(dpsi_2q_to_m1))));
                            iv perim = sub(pos_perim, ang_cost);
                            if (perim.lo > 0.0) {
                                double endp_hi = divp(add(mul(pt(up1(4.0 + 2.0 * l_ric)), E_ANG), pt(6.0 * vd->two_qmax_hi)), pt(ko)).hi;
                                double saw_bulk_hi = mul(pt(bulk_saw_c_in), isqrt(divp(pt(rho_ha.hi), pt(ko)))).hi;
                                double saw_tp_hi = 0.0;
                                {
                                    double cur_v = v1_min;
                                    while (up1(2.0 * cur_v) < vh_min) {
                                        double nxt_v = dn1(2.0 * cur_v), gap_lo = dn1(vh_min - nxt_v);
                                        if (!(gap_lo > 0.0)) break;
                                        saw_tp_hi = up1(saw_tp_hi + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(pt(gap_lo)))))).hi);
                                        cur_v = nxt_v;
                                    }
                                    double A_d = 0.5 / sqrt_seed(vh_min), B_d = (3.14159265 * 0.5) / (16.0 * ko * sqrt_seed(cur_v));
                                    double cr = cbrt_seed(B_d / (2.0 * A_d)); iv L2 = pt(fmax_(1e-30, cr * cr));
                                    double sl2 = mul(pt(0.5), pt(fmin_(isqrt(L2).hi, divp(L2, isqrt(pt(vh_min))).hi))).hi;
                                    saw_tp_hi = up1(saw_tp_hi + up1(sl2 + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(L2))))).hi));
                                }
                                double vdc_tp_hi = vaaler_vdc_outer_deg_hi(vd, ma, mu2_lo, ko);
                                double vdc_bulk_hi = vaaler_vdc_bulk_deg_hi(vd, ma, ha, hb, ko);
                                double tot_err = up1(up1(endp_hi + saw_bulk_hi) + up1(saw_tp_hi + up1(vdc_tp_hi + vdc_bulk_hi)));
                                if (dn1(perim.lo - tot_err) >= 0.0) ok_g = 1;
                            }
                        }
                    }
                }
                if (p < 22) { if (ok_g) { fnd = 1; p = 21; } else { lo = hi; hi *= 2.0; } }
                else { if (ok_g) hi = ko; else lo = ko; }
            }
            if (fnd && hi < best_ko) best_ko = hi;
        }
    }
    if (!(best_ko < 1e200)) return 0;
    *kout0_out = best_ko;
    return 1;
}

/* Mode B upgraded with Vaaler N in {3, 7, 15} + Airy First-Zero TP + 3-line Angular TP split! */
static int find_p4_hybrid_kout0(double ma, double mb, double ha, double hb, double *kout0_out)
{
    double mu2_lo = dn1(ma + ha), mu2_hi = up1(mb + hb);
    double eps1_lo = eexp(-up1(2.0 * mb)).lo;
    double eps1_hi = (ma <= 0.0) ? 1.0 : fmin_(1.0, eexp(-dn1(2.0 * ma)).hi);
    double eps2_hi = fmin_(1.0, eexp(-dn1(2.0 * mu2_lo)).hi);
    iv rho_lo = eexp(-up1(hb)), rho_hi = eexp(-dn1(ha));

    double F2_ok_lo = divp(pt(I_norm(mk(0.0, eps2_hi), 0.0).lo), PI).lo;
    iv I_ma_iv = mul(I_norm(mk(eexp(-up1(2.0 * ma)).lo, eps1_hi), 0.0), eexp(dn1(ma)));
    double psi_tot_ok_hi = divp(pt(0.5), PI).hi;
    {
        iv ema = eexp(ma), emma = divp(pt(1.0), ema);
        iv sh_ma = mul(pt(0.5), sub(ema, emma));
        double pt2 = divp(pt(sub(pt(0.5), mul(pt(sh_ma.lo), eexp(-up1(mu2_hi)))).hi), PI).hi;
        if (pt2 > 0.0 && pt2 < psi_tot_ok_hi) psi_tot_ok_hi = pt2;
    }
    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_hi)), sub(pt(1.0), pt(eps2_hi)))).lo;
    if (!(vh_min > 0.0)) return 0;

    double dpsi_2q_ok_hi = divp(mul(sub(eexp(-dn1(ma)), eexp(-up1(mu2_hi))), eexp(-dn1(mu2_lo))), PI).hi;
    double bulk_saw_c_in = sawtooth_bulk_coeff_hi(mk(eps1_lo, eps1_hi), dn1(ha));
    double sh2_2_in_hi = mul(pt(0.5), sub(eexp(up1(2.0 * hb)), mul(mul(pt(eps1_lo), pt(eps1_lo)), eexp(-up1(2.0 * hb))))).hi;

    double cands[10];
    int nc = 0;
    double offsets[8] = {0.02, 0.04, 0.07, 0.12, 0.20, 0.32, 0.50, 0.80};
    for (int i = 0; i < 8; i++) {
        double m = mb + offsets[i];
        if (m < 0.05) m = 0.05 + 0.02 * i;
        if (m < mu2_lo - 0.02) cands[nc++] = m;
    }
    if (nc == 0 && mu2_lo > mb + 0.01) cands[nc++] = 0.5 * (mb + mu2_lo);

    double best_ko = 1e300;
    for (int ivd = 0; ivd < 3; ivd++) {
        const vaaler_deg_t *vd = &V_DEGS[ivd];
        for (int ic = 0; ic < nc; ic++) {
            double mu_ang = cands[ic];
            if (!(mu_ang > mb && mu_ang < mu2_lo)) continue;
            iv e_ang = eexp(mu_ang), em_ang = divp(pt(1.0), e_ang);
            iv sh_ang = mul(pt(0.5), sub(e_ang, em_ang));
            iv sh_ang3 = mul(sh_ang, mul(sh_ang, sh_ang));
            if (!(sh_ang3.lo > 0.0)) continue;

            iv eps_ang_iv = mk(eexp(-up1(2.0 * mu_ang)).lo, eexp(-dn1(2.0 * mu_ang)).hi);
            iv I_ang_iv = mul(I_norm(eps_ang_iv, 0.0), e_ang);
            double dI_sliv_ok_hi = divp(mul(pt(fmax_(0.0, sub(I_ang_iv, I_ma_iv).hi)), eexp(-dn1(mu2_lo))), PI).hi;
            double F1_ok_lo      = divp(mul(pt(I_ma_iv.lo), eexp(-up1(mu2_hi))), PI).lo;

            double dpsi_sliv2q_hi = 0.0;
            {
                iv sh_a2 = mul(sh_ang, sh_ang);
                double u_top = fmin_(mu_ang, mu2_hi);
                double p1 = 0.0;
                if (u_top > ma) {
                    iv ch_u = mul(pt(0.5), add(eexp(u_top), eexp(-u_top)));
                    iv ch_a = mul(pt(0.5), add(eexp(ma), eexp(-ma)));
                    p1 = fmax_(0.0, sub(ch_u, ch_a).hi);
                }
                double p2 = 0.0;
                if (mu2_hi > mu_ang) {
                    const int NP = 48;
                    iv DM = divp(sub(pt(mu2_hi), pt(mu_ang)), pt((double)NP));
                    for (int j = 0; j < NP; j++) {
                        double m_lo = add(pt(mu_ang), mul(pt((double)j), pt(DM.lo))).lo;
                        iv em = eexp(m_lo), emm = divp(pt(1.0), em);
                        iv sh_m = mul(pt(0.5), sub(em, emm));
                        iv ra = sub(mul(sh_m, sh_m), pt(sh_a2.hi));
                        double rlo = (ra.lo > 0.0) ? sqrt_lo(ra.lo) : 0.0;
                        iv fh = divp(pt(sh_a2.hi), add(pt(sh_m.lo), pt(rlo)));
                        p2 = up1(p2 + mul(pt(fh.hi), pt(DM.hi)).hi);
                    }
                }
                dpsi_sliv2q_hi = divp(mul(pt(up1(p1 + p2)), eexp(-dn1(mu2_lo))), PI).hi;
            }

            double vang_min = mul(pt(2.0), mul(eexp(-up1(2.0 * mu2_hi)), mul(pt(sh_ang.lo), pt(sh_ang.lo)))).lo;
            if (!(vang_min > 0.0 && vang_min < vh_min)) continue;

            iv LB = pt(3.0), lb32 = mul(LB, isqrt(LB));
            int use_in_D0 = (ma >= 0.28);
            double D0_in_hi, tb_base;
            if (use_in_D0) {
                iv sh2_1 = mul(pt(0.5), sub(pt(1.0), mul(pt(eps1_lo), pt(eps1_lo))));
                D0_in_hi = mul(LB, icbrt(mul(sh2_1, sh2_1))).hi;
                tb_base = divp(pt(3.0), mul(mul(pt(8.0), PI), lb32)).hi;
            } else {
                D0_in_hi = mul(LB, icbrt(mul(pt(sh2_2_in_hi), pt(sh2_2_in_hi)))).hi;
                tb_base = divp(pt(7.0), mul(mul(pt(24.0), PI), lb32)).hi;
            }
            double dmax_tp = up1(mu2_hi - mu_ang);
            double dmax_sliv = up1(mu2_hi - ma);

            double lo = 40.0, hi = 80.0;
            int fnd = 0;
            for (int p = 0; p < 46; p++) {
                double ko = (p < 22) ? hi : (0.5 * (lo + hi));
                int ok_g = 0;
                double kap_in_lo = mul(pt(ko), pt(rho_lo.lo)).lo;
                iv KIN = pt(kap_in_lo);
                iv k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));
                double k_lo = mul(pt(ko), eexp(-up1(mu2_hi))).lo;
                double kap_ang_lo = mul(pt(k_lo), pt(e_ang.lo)).lo;

                double tau_bulk = tb_base;
                int bulk_ok = (kap_in_lo > 2.0);
                iv one_p_e1 = add(pt(1.0), pt(eps1_lo));
                if (!(mul(mul(pt(0.25), mul(one_p_e1, one_p_e1)), k23).lo > D0_in_hi)) bulk_ok = 0;
                if (bulk_ok && use_in_D0) {
                    iv s1 = mul(pt(0.5), sub(pt(1.0), pt(eps1_hi)));
                    if (!(s1.lo > 0.0)) bulk_ok = 0;
                    else {
                        iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
                        if (!(w_low.hi < 0.90)) bulk_ok = 0;
                        else { double tb_alt = divp(mul(pt(1.5), w_low), PI).hi; if (tb_alt > tau_bulk) tau_bulk = tb_alt; }
                    }
                }
                double l_ric = 1e9;
                int ric_ok = (kap_ang_lo > 4.0) && tau_tp_best_cert_hi(mu_ang, dmax_tp, kap_ang_lo, &l_ric);
                double tb_sliv = (k_lo > 0.1) ? tau_band_cert_hi(ma, dmax_sliv, k_lo, 0) : 1e9;
                iv w_ang = (k_lo > 0.0) ? divp(pt(1.0), mul(pt(4.0), mul(pt(k_lo), pt(sh_ang3.lo)))) : pt(1e9);

                if (bulk_ok && ric_ok && tb_sliv < 1e4 && w_ang.hi < 0.45) {
                    double L_sliv = up1(0.5 + tb_sliv);
                    iv c_bulk = sub(pt(0.5), pt(tau_bulk));
                    iv c_tp   = sub(pt(0.5), pt(l_ric));
                    if (c_bulk.lo >= c_tp.hi && c_tp.lo > 0.0) {
                        iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                        iv ER = add(pt(vd->two_CN_hi), mul(mul(pt(4.0), PI), mul(pt(vd->sum_jc_hi), delta_ang)));

                        double df_tr = divp(mul(isqrt(mul(pt(2.0), pt(D0_in_hi))), pt(rho_hi.hi)), pt(k13.lo)).hi;
                        iv pos_main = add(mul(c_tp, pt(F2_ok_lo)), mul(sub(c_bulk, pt(c_tp.hi)), pt(F1_ok_lo)));
                        iv sliv_pen = add(mul(add(pt(c_tp.hi), pt(tb_sliv)), pt(dI_sliv_ok_hi)),
                                          mul(add(pt(c_bulk.hi), pt(tb_sliv)), pt(df_tr)));
                        iv pos_perim = sub(pos_main, sliv_pen);

                        double E_TP_ANG = 2.6370;
                        iv e_tp_ex = pt(fmax_(0.0, sub(pt(E_TP_ANG), pt(ER.lo)).hi));
                        iv e_sl_ex = pt(fmax_(0.0, sub(E_ANG, pt(ER.lo)).hi));
                        iv ang_cost = add(mul(ER, pt(psi_tot_ok_hi)),
                                          add(mul(e_tp_ex, pt(dpsi_2q_ok_hi)), mul(e_sl_ex, pt(dpsi_sliv2q_hi))));
                        iv perim = sub(pos_perim, ang_cost);

                        if (perim.lo > 0.0) {
                            double endp_hi = divp(add(mul(pt(up1(4.0 + 2.0 * L_sliv)), E_ANG), pt(4.0 * vd->two_qmax_hi)), pt(ko)).hi;
                            double saw_bulk_hi = mul(pt(bulk_saw_c_in), isqrt(divp(pt(rho_hi.hi), pt(ko)))).hi;
                            double saw_s1 = up1(0.5 * up1(df_tr + dI_sliv_ok_hi));
                            double saw_s2 = up1(0.5 * df_tr + mul(pt(rho_hi.hi), pt(sawtooth_band_term_hi(mk(eps1_lo, eps1_hi), dn1(ha), sh2_2_in_hi, kap_in_lo))).hi);
                            double saw_sliv_hi = (saw_s1 < saw_s2) ? saw_s1 : saw_s2;
                            double saw_tp_hi = 0.0;
                            {
                                double cur_v = vang_min;
                                while (up1(2.0 * cur_v) < vh_min) {
                                    double nxt_v = dn1(2.0 * cur_v), gap_lo = dn1(vh_min - nxt_v);
                                    if (!(gap_lo > 0.0)) break;
                                    saw_tp_hi = up1(saw_tp_hi + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(pt(gap_lo)))))).hi);
                                    cur_v = nxt_v;
                                }
                                double A_d = 0.5 / sqrt_seed(vh_min), B_d = (3.14159265 * 0.5) / (16.0 * ko * sqrt_seed(cur_v));
                                double cr = cbrt_seed(B_d / (2.0 * A_d)); iv L2 = pt(fmax_(1e-30, cr * cr));
                                double sl2 = mul(pt(0.5), pt(fmin_(isqrt(L2).hi, divp(L2, isqrt(pt(vh_min))).hi))).hi;
                                saw_tp_hi = up1(saw_tp_hi + up1(sl2 + divp(mul(PI, pt(0.5)), mul(pt(16.0), mul(pt(ko), mul(isqrt(pt(cur_v)), isqrt(L2))))).hi));
                            }
                            double vdc_tp_hi = vaaler_vdc_outer_deg_hi(vd, mu_ang, mu2_lo, ko);
                            double tot_err = up1(up1(endp_hi + saw_bulk_hi) + up1(up1(saw_sliv_hi + saw_tp_hi) + vdc_tp_hi));
                            if (dn1(perim.lo - tot_err) >= 0.0) ok_g = 1;
                        }
                    }
                }
                if (p < 22) { if (ok_g) { fnd = 1; p = 21; } else { lo = hi; hi *= 2.0; } }
                else { if (ok_g) hi = ko; else lo = ko; }
            }
            if (fnd && hi < best_ko) best_ko = hi;
        }
    }
    if (!(best_ko < 1e200)) return 0;
    *kout0_out = best_ko;
    return 1;
}


static double F_prime_v_hi(double v, double eps2_lo);
static double psi_prime_v_lo(double v, double eps2_lo, double eps2_hi, double vh_min);
static double psi_prime_top_lo(double l2_d, double eps2_lo, double eps2_hi);

/* Stage 4 Decoupled Outer Stage 4 with Vaaler N in {7, 15} + Airy First-Zero TP! */
static int find_p4_decoupled_outer_kout0(double ma, double ha_min, double hb_val, double *kout0_out)
{
    double H_min = dn1(ma + ha_min);
    if (!(H_min >= 1.50)) return 0;
    iv eps2_hi = eexp(-dn1(2.0 * H_min));
    iv sh2_h = mul(pt(0.5), sub(eexp(up1(2.0 * H_min)), eps2_hi));
    iv ch2_h = mul(pt(0.5), add(eexp(up1(2.0 * H_min)), eps2_hi));
    iv F2_ok = divp(pt(I_norm(mk(0.0, eps2_hi.hi), 0.0).lo), PI);
    double psi_tot_hi = divp(pt(0.5), PI).hi;
    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), eps2_hi), sub(pt(1.0), eps2_hi))).lo;
    if (!(vh_min > 0.0)) return 0;
    double L1_hi = 0.81837;

    double best_ko = 1e300;
    static const double HC_LIST[10] = {1.10, 1.40, 1.70, 2.00, 2.35, 2.70, 3.05, 3.40, 3.75, 4.10};
    for (int ivd = 3; ivd < 5; ivd++) {
        const vaaler_deg_t *vd = &V_DEGS[ivd];
        for (int ih = 0; ih < 10; ih++) {
            double hc = HC_LIST[ih];
            if (!(hc < H_min - 0.10)) continue;
            double mus = dn1(H_min - hc);
            double dpsi_cut = dpsi_cut_hi(H_min, eexp(-dn1(2.0 * mus)).hi);
            iv em2hc = eexp(-up1(2.0 * hc));
            iv ems = eexp(mus), emms = divp(pt(1.0), ems);
            iv sh_s = mul(pt(0.5), sub(ems, emms));
            iv sh_s3 = mul(sh_s, mul(sh_s, sh_s));
            iv v_s = mul(pt(0.25), mul(em2hc, mul(sub(pt(1.0), eexp(-dn1(2.0 * mus))), sub(pt(1.0), eexp(-dn1(2.0 * mus))))));
            if (!(v_s.lo > 0.0 && v_s.lo < vh_min && sh_s3.lo > 0.0)) continue;
            double I_s_ok_hi = divp(mul(I_norm(mk(0.0, eexp(-dn1(2.0 * mus)).hi), 0.0), eexp(-dn1(hc))), PI).hi;

            double lo = 40.0, hi = 80.0;
            int fnd = 0;
            for (int p = 0; p < 44; p++) {
                double ko = (p < 20) ? hi : (0.5 * (lo + hi));
                int ok_g = 0;
                double kap_s = mul(pt(ko), eexp(-up1(hc))).lo;
                double k_lo = mul(pt(ko), eexp(-up1(ma + hb_val))).lo;
                double l_tp = 1e9;
                if (kap_s > 4.0 && k_lo > 0.0 && tau_tp_best_cert_hi(mus, hc, kap_s, &l_tp)) {
                    iv w_ang = divp(pt(1.0), mul(pt(4.0), mul(pt(k_lo), pt(sh_s3.lo))));
                    if (w_ang.hi < 0.45) {
                        iv c_tp = sub(pt(0.5), pt(l_tp));
                        if (c_tp.lo > 0.0) {
                            iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                            iv ER = add(pt(vd->two_CN_hi), mul(mul(pt(4.0), PI), mul(pt(vd->sum_jc_hi), delta_ang)));
                            iv perim = sub(sub(mul(c_tp, F2_ok), mul(pt(up1(c_tp.hi + L1_hi)), pt(I_s_ok_hi))),
                                           add(mul(ER, pt(psi_tot_hi)), mul(pt(fmax_(0.0, sub(E_ANG, pt(ER.lo)).hi)), pt(dpsi_cut))));
                            if (perim.lo > 0.0) {
                                double endp_hi = divp(add(mul(pt(up1(4.0 + 2.0 * L1_hi)), E_ANG), pt(4.0 * vd->two_qmax_hi)), pt(ko)).hi;
                                double saw_hi = 0.0;
                                {
                                    double cur_v = v_s.lo;
                                    while (up1(2.0 * cur_v) < 0.85 * vh_min) {
                                        double nxt_v = dn1(2.0 * cur_v);
                                        double fp = F_prime_v_hi(cur_v, 0.0);
                                        double psip = psi_prime_v_lo(nxt_v, 0.0, eps2_hi.hi, vh_min);
                                        if (!(psip > 0.0 && fp < 1e100)) { saw_hi = 1e300; break; }
                                        saw_hi = up1(saw_hi + divp(pt(fp), mul(pt(8.0), mul(pt(ko), pt(psip)))).hi);
                                        cur_v = nxt_v;
                                    }
                                    if (saw_hi < 1e100) {
                                        double fp_cur = F_prime_v_hi(cur_v, 0.0);
                                        double fp_top = F_prime_v_hi(dn1(0.5 * vh_min), 0.0);
                                        double A_n = 0.5 * fp_top;
                                        double B_n = (3.14159265 * 0.5 * fp_cur) / (8.0 * ko);
                                        double cr = cbrt_seed(B_n / (2.0 * A_n));
                                        double l2_d = fmin_(dn1(0.5 * (vh_min - cur_v)), fmax_(1e-30, cr * cr));
                                        if (l2_d > 0.0) {
                                            double v_cut2 = dn1(vh_min - l2_d);
                                            double fp_v2 = F_prime_v_hi(v_cut2, 0.0);
                                            double psip_v2 = psi_prime_top_lo(l2_d, 0.0, eps2_hi.hi);
                                            double sl2 = mul(pt(0.5), mul(pt(fp_v2), pt(l2_d))).hi;
                                            double bon = (psip_v2 > 0.0) ? divp(pt(fp_cur), mul(pt(8.0), mul(pt(ko), pt(psip_v2)))).hi : 1e300;
                                            saw_hi = up1(saw_hi + up1(sl2 + bon));
                                        } else {
                                            saw_hi = 1e300;
                                        }
                                    }
                                }
                                double vdc_hi = vaaler_vdc_outer_deg_hi(vd, mus, H_min, ko);
                                double tot_err = up1(endp_hi + up1(saw_hi + vdc_hi));
                                if (dn1(perim.lo - tot_err) >= 0.0) ok_g = 1;
                            }
                        }
                    }
                }
                if (p < 20) { if (ok_g) { fnd = 1; p = 19; } else { lo = hi; hi *= 2.0; } }
                else { if (ok_g) hi = ko; else lo = ko; }
            }
            if (fnd && hi < best_ko) best_ko = hi;
        }
    }
    (void)sh2_h; (void)ch2_h;
    if (!(best_ko < 1e200)) return 0;
    *kout0_out = best_ko;
    return 1;
}

static int find_p4_best_kout0(double ma, double mb, double ha, double hb, double q2max, double *kout0_out)
{
    double best = 1e300, t = 1e300, hc = -1.0;
    {
        iv eps1_box = mk(eexp(-up1(2.0 * mb)).lo, (ma <= 0.0) ? 1.0 : fmin_(1.0, eexp(-dn1(2.0 * ma)).hi));
        s4_ctx_t c_in;
        s4_ctx_init(&c_in, ma, mb, 0, eps1_box, ha, hb);
        double k0_in = 0.0;
        if (s4_monotone_only_k0(&c_in, &k0_in)) {
            double ko4 = mul(pt(k0_in), eexp(up1(hb))).hi;
            if (ko4 < best) best = ko4;
        }
    }
    if (find_outer_kout0_combined(ma, ha, 0, hb, q2max, &t, &hc) && t < best) best = t;
    if (best > 5000.0 && find_p4_decoupled_outer_kout0(ma, ha, hb, &t) && t < best) best = t;
    if (best > 3000.0 && find_compact_bptp_kout0(ma, mb, ha, hb, q2max, &t) && t < best) best = t;
    if (best > 5000.0 && find_p4_bptp_kout0(ma, mb, ha, hb, &t) && t < best) best = t;
    if ((ma < 0.35 || best > 8000.0) && find_p4_hybrid_kout0(ma, mb, ha, hb, &t) && t < best) best = t;
    if (!(best < 1e200)) return 0;
    *kout0_out = best;
    return 1;
}

/* ==========================================================================
 * V5 Fast Exact Compact-Box Outer-Scaled Confocal Monotone Bridge
 *   - Built on Stage 2 committed fast Jacobi/N_sub RR + lazy Sturm
 *   - 16-cell exact concave F_secant_lo
 *   - Riccati across [beta_bulk, beta_tp_start] transition band (mu_ref = ma - dm)
 *   - Pure ntab=32768 table lookup, with optional fallback polar refinement
 * ========================================================================== */
#define MY_OUT_MAX 192
#define ntab_MAX 131072
#define NTIERS 8

typedef struct {
    int n_cells;
    double dy_lo;
    iv eps2_sq;
    iv U_end[MY_OUT_MAX + 1];
    iv U_mid[MY_OUT_MAX];
    double M1_hi[MY_OUT_MAX + 1];
} psi_out_prof_t;

static void psi_out_prof_init_n(psi_out_prof_t *pp, double eps2_lo, double ha, int n_cells)
{
    if (n_cells > MY_OUT_MAX) n_cells = MY_OUT_MAX;
    pp->n_cells = n_cells;
    iv DY = divp(pt(ha), pt((double)n_cells));
    pp->dy_lo = DY.lo;
    pp->eps2_sq = mul(pt(eps2_lo), pt(eps2_lo));
    for (int j = 0; j <= n_cells; j++) {
        iv t2 = mul(mul(pt(2.0), pt((double)j)), DY);
        iv et = eexp_iv(t2);
        iv emt = divp(pt(1.0), et);
        pp->U_end[j] = add(emt, mul(pp->eps2_sq, et));
        double m1 = mul(pt(2.0), sub(emt, mul(pp->eps2_sq, et))).hi;
        pp->M1_hi[j] = (m1 > 1e-12) ? m1 : 1e-12;
    }
    for (int j = 0; j < pp->n_cells; j++) {
        iv t2 = mul(mul(pt(2.0), pt((double)j + 0.5)), DY);
        iv et = eexp_iv(t2);
        iv emt = divp(pt(1.0), et);
        pp->U_mid[j] = add(emt, mul(pp->eps2_sq, et));
    }
}

static double psi_out_lo(const psi_out_prof_t *pp, double beta_out)
{
    iv B2 = mul(pt(2.0), pt(beta_out));
    iv B4 = mul(pt(4.0), pt(beta_out));
    iv C4 = mul(pt(4.0), pp->eps2_sq);
    double s_lo = 0.0;

    for (int j = 0; j < pp->n_cells; j++) {
        iv u0 = pp->U_end[j];
        if (u0.lo <= B2.hi) break;
        iv u1 = pp->U_end[j + 1];
        if (u1.lo > B2.hi) {
            iv s1 = add(sub(mul(u1, u1), mul(B4, u1)), C4);
            if (s1.lo >= 0.0) {
                double dm = dn1(pp->U_mid[j].lo - B2.hi);
                if (dm > 0.0) s_lo = dn1(s_lo + sqrt_lo(dm));
                continue;
            }
            iv s0 = add(sub(mul(u0, u0), mul(B4, u0)), C4);
            if (s0.hi <= 0.0) {
                double d0 = dn1(u0.lo - B2.hi);
                double d1 = dn1(u1.lo - B2.hi);
                if (d0 > 0.0 && d1 > 0.0) {
                    s_lo = dn1(s_lo + dn1(0.5 * dn1(sqrt_lo(d0) + sqrt_lo(d1))));
                    continue;
                }
            }
            {
                double d1 = dn1(u1.lo - B2.hi);
                if (d1 > 0.0) s_lo = dn1(s_lo + sqrt_lo(d1));
            }
        } else {
            double d0 = dn1(u0.lo - B2.hi);
            if (d0 > 0.0 && pp->dy_lo > 0.0) {
                iv D0 = pt(d0);
                iv num = mul(pt(2.0), mul(D0, isqrt(D0)));
                iv den = mul(pt(3.0), mul(pt(pp->M1_hi[j]), pt(pp->dy_lo)));
                s_lo = dn1(s_lo + divp(num, den).lo);
            }
        }
    }
    return divp(mul(pt(pp->dy_lo), pt(s_lo)), mul(pt(2.0), PI)).lo;
}

static void rr_out_init(rr_mat_t *rr, double eps2_lo, double ha, double hb, int is_dn)
{
    double h_pot = is_dn ? ha : hb;
    rr->ha = ha;
    rr->is_dn = is_dn;
    iv HP = pt(h_pot);
    iv HP2_4 = mul(pt(4.0), mul(HP, HP));
    iv PI2 = mul(PI, PI);
    iv e2h = eexp(up1(2.0 * h_pot));
    iv em2h = divp(pt(1.0), e2h);
    iv eps2_sq = mul(pt(eps2_lo), pt(eps2_lo));

    iv Im[2 * K_RR + 2];
    for (int m = 0; m <= 2 * K_RR + 1; m++) {
        iv t1 = (m & 1) ? add(pt(1.0), em2h) : sub(pt(1.0), em2h);
        iv t2 = (m & 1) ? sub(mk(-e2h.hi, -e2h.lo), pt(1.0)) : sub(e2h, pt(1.0));
        iv num = mul(HP, add(t1, mul(eps2_sq, t2)));
        iv den = add(HP2_4, mul(pt((double)(m * m)), PI2));
        Im[m] = divp(num, den);
    }

    if (!is_dn) {
        rr->B0[0][0] = Im[0];
        for (int s = 1; s < K_RR; s++) {
            iv v = mul(SQRT2, Im[s]);
            rr->B0[0][s] = v;
            rr->B0[s][0] = v;
        }
        for (int r = 1; r < K_RR; r++) {
            for (int s = 1; s < K_RR; s++) {
                int d = (r >= s) ? (r - s) : (s - r);
                rr->B0[r][s] = add(Im[d], Im[r + s]);
            }
        }
    } else {
        for (int r = 0; r < K_RR; r++) {
            for (int s = 0; s < K_RR; s++) {
                int d = (r >= s) ? (r - s) : (s - r);
                rr->B0[r][s] = add(Im[d], Im[r + s + 1]);
            }
        }
    }
    for (int r = 0; r < K_RR; r++)
        for (int s = 0; s < K_RR; s++)
            rr->B0_mid[r][s] = 0.5 * (rr->B0[r][s].lo + rr->B0[r][s].hi);
}

static iv W_out_box_hi(double ma, double hb)
{
    iv em2hb = eexp(-up1(2.0 * hb));
    iv e4ma  = eexp(-dn1(4.0 * ma));
    return divp(mul(sub(pt(1.0), em2hb), add(pt(1.0), mul(e4ma, em2hb))), pt(16.0));
}


static double F_tp_trap_lo(double beta, iv eps_box)
{
    /* Rigorous lower bound on F(beta, eps)/ko over ALL eps in [eps_box.lo, eps_box.hi] when beta <= eps_box.lo!
     * For every fixed eps in [eps_lo, eps_hi] with beta <= eps_lo:
     *   eta0(eps) = 0.5*arccos(beta/eps) <= eta0_hi where r_lo = min_{eps in box}(beta/eps):
     *     if beta >= 0: r_lo = beta / eps_hi; if beta < 0: r_lo = beta / eps_lo (requires beta > -eps_lo).
     * On [eta0_hi, pi/2], f(eta; eps) = sqrt(0.5*(beta - eps*cos(2*eta))) is strictly concave in eta!
     * Moreover, for fixed eta:
     *   - if cos(2*eta) >= 0: beta - eps*cos(2*eta) >= beta - eps_hi*cos(2*eta),
     *   - if cos(2*eta) <  0: beta - eps*cos(2*eta) >= beta - eps_lo*cos(2*eta).
     * Even cleaner: on [eta0_hi, pi/2], for every FIXED eps in box, trapezoid rule on ANY nodes eta_j >= eta0(eps)
     * with f(eta_0; eps) >= 0 is <= int_{eta0(eps)}^{pi/2} f(eta; eps) d(eta), AND replacing each node value
     * f(eta_j; eps) by its box minimum min_{eps in box} f(eta_j; eps) preserves the lower bound! */
    if (!(eps_box.lo > 0.0 && beta > -eps_box.lo && beta <= eps_box.lo)) return 0.0;
    iv r = (beta >= 0.0) ? divp(pt(beta), pt(eps_box.hi)) : divp(pt(beta), pt(eps_box.lo));
    double r_lo = r.lo;
    if (r_lo <= -1.0) return 0.0;
    if (r_lo >= 1.0) r_lo = 1.0;
    iv ac = (r_lo >= 0.0) ? iacos01(pt(r_lo)) : sub(PI, iacos01(pt(-r_lo)));
    double eta0_hi = mul(pt(0.5), ac).hi;
    iv HPI = mul(pt(0.5), PI);
    double pi2_lo = HPI.lo;
    double pi2_hi = HPI.hi;
    if (!(eta0_hi < pi2_lo)) return 0.0;

    const int NT = 48;
    iv H = divp(sub(pt(pi2_lo), pt(eta0_hi)), pt((double)NT));
    if (!(H.lo > 0.0)) return 0.0;
    double sum_lo = 0.0;
    double b_half = dn1(0.5 * beta);
    double e_hi_half = up1(0.5 * eps_box.hi);
    double e_lo_half = dn1(0.5 * eps_box.lo);
    for (int j = 1; j <= NT; j++) {
        double th_lo = dn1(2.0 * dn1(eta0_hi + dn1((double)j * H.lo)));
        double arg;
        if (j == NT) {
            /* eta = pi/2, cos(2*eta) = -1 < 0 -> use eps_lo! */
            arg = dn1(b_half + e_lo_half);
        } else if (th_lo <= pi2_hi) {
            /* 2*eta may be <= pi/2 (eta <= pi/4 or straddling pi/4):
             * cos(2*eta) <= cos(th_lo) <= cos_q_hi(th_lo) >= 0 -> multiply by eps_hi! */
            double c2_hi = cos_q_hi(th_lo);
            arg = dn1(b_half - up1(e_hi_half * c2_hi));
        } else {
            /* Strictly 2*eta >= th_lo > pi/2 (eta > pi/4) => cos(2*eta) < 0 strictly!
             * -cos(2*eta) = cos(pi - 2*eta) >= cos(rem_hi) >= cos_q_lo(rem_hi) >= 0, multiply by eps_lo! */
            double rem_hi = sub(PI, pt(th_lo)).hi;
            if (rem_hi < 0.0) rem_hi = 0.0;
            double neg_c2_lo = cos_q_lo(rem_hi);
            arg = dn1(b_half + dn1(e_lo_half * neg_c2_lo));
        }
        double fv = (arg > 0.0) ? sqrt_lo(arg) : 0.0;
        double wt = (j == NT) ? 0.5 : 1.0;
        sum_lo = dn1(sum_lo + dn1(wt * fv));
    }
    return divp(mul(pt(4.0), mul(pt(H.lo), pt(sum_lo))), PI).lo;
}

/* Rigorous modified Prufer phase-loss bound for M'' + p M = 0, M'(mu1) = 0:
 *   theta(mu1) = 0, theta' = sqrt(p) * (1 - w * sin(2*theta)), w = p'/(4*p^(3/2)) >= 0.
 *   Loss = int_0^Theta w*sin(2*theta) dtheta + int_{mu1}^{mu2} w^2*sqrt(p)*sin^2(2*theta) dmu.
 *   Linear term <= w_max (unimodal layer-cake); quadratic term <= (ln(2)/4 + sqrt(2)/2)*w_max
 *   for alpha in [-1, 1) (giving loss/pi < 0.5986*w_max < 2/pi*w_max < 0.6405*w_max), and
 *   <= 0.5*w1 for alpha >= 1 (giving loss/pi <= 1.5*w1/pi, valid for all beta <= beta_out). */
static int bulk_unimodal_tau_hi(double beta_out, double ko, double eps2_lo, double eps2_hi,
                                double eps1_lo, double eps1_hi, double rho_lo, double rho_hi,
                                double *tau_out)
{
    double q_lo = dn1(0.25 * dn1(eps2_lo * dn1(ko * ko)));
    if (beta_out < eps2_lo && q_lo > 0.0) {
        double alpha_hi = (beta_out >= 0.0) ? divp(pt(beta_out), pt(eps2_lo)).hi
                                            : divp(pt(beta_out), pt(eps2_hi)).hi;
        if (alpha_hi < 0.9999) {
            if (alpha_hi < -1.0) alpha_hi = -1.0;
            iv A = pt(alpha_hi);
            iv xs = add(mk(-alpha_hi, -alpha_hi), isqrt(add(mul(A, A), pt(3.0))));
            iv X1 = mul(pt(0.5), add(divp(pt(1.0), pt(eps1_hi)), pt(eps1_hi)));
            iv Xu = (X1.lo > xs.hi) ? X1 : xs;
            iv num = isqrt(sub(mul(Xu, Xu), pt(1.0)));
            iv d = sub(Xu, A);
            if (d.lo > 0.0) {
                iv d32 = mul(pt(d.lo), isqrt(pt(d.lo)));
                iv wmax = divp(pt(num.hi), mul(pt(2.0), mul(isqrt(mul(pt(2.0), pt(q_lo))), pt(d32.lo))));
                if (wmax.hi < 0.95) {
                    *tau_out = up1(0.6405 * wmax.hi);
                    return 1;
                }
            }
        }
    }
    if (beta_out >= eps2_hi) {
        double beta_in_lo = dn1(0.5 * dn1(dn1(rho_lo * rho_lo) * dn1(1.0 + dn1(eps1_lo * eps1_lo))));
        double gap = dn1(beta_in_lo - beta_out);
        if (gap > 0.0) {
            double num = up1(up1(rho_hi * rho_hi) * up1(1.0 - dn1(eps1_lo * eps1_lo)));
            /* w(mu1) = p'(mu1) / (4 * p(mu1)^(3/2)) = (rho^2*(1-eps1^2)) / (2*sqrt(2)*ko*gap^(3/2)) */
            double den = dn1(dn1(2.0 * SQRT2.lo) * dn1(ko * dn1(gap * sqrt_lo(gap))));
            if (den > 0.0) {
                double w1 = up1(num / den);
                if (w1 < 0.95) {
                    *tau_out = divp(mul(pt(1.5), pt(w1)), PI).hi;
                    return 1;
                }
            }
        }
    }
    return 0;
}

static double F_fast_accurate_lo(double bk, iv eps2_box)
{
    double ehi = eps2_box.hi;
    if (bk >= ehi) {
        if (ehi <= 0.005 * bk) return F_paired_2sqrt_lo(bk, ehi);
        double fs = F_secant_lo(bk, ehi);
        double fp = F_paired_2sqrt_lo(bk, ehi);
        return (fs > fp) ? fs : fp;
    }
    double ft = F_tp_trap_lo(bk, eps2_box);
    if (ft > 0.0) return ft;
    return F_over_kap_lo(bk, eps2_box);
}

static void precomp_f_aux_v5(double bk, iv eps_box, double *f_out, double *sq_out, double *inv_d32_out)
{
    *f_out = F_fast_accurate_lo(bk, eps_box);
    double d2q = dn1(dn1(0.5 * bk) - up1(0.5 * eps_box.hi));
    *sq_out = (d2q > 0.0) ? sqrt_lo(d2q) : -1.0;
    double dlo = dn1(bk - eps_box.hi);
    if (dlo > 0.0) {
        double den = dn1(SQRT2.lo * dn1(dlo * sqrt_lo(dlo)));
        *inv_d32_out = (den > 0.0) ? up1(eps_box.hi / den) : 1e30;
    } else {
        *inv_d32_out = 1e30;
    }
}


/* Zero-libm outward-rounded Angular Airy-Prufer lower bound on c_ang for BOTH N* and D*
 * on a signed alpha = b/(2q) band [a_lo, a_hi] subset (-1, 1) with EITHER a_lo >= 0 OR a_hi <= 0! */
static int angular_airy_band_c_lo(double q_lo, double a_lo_b, double a_hi_b, double *c_out)
{
    if (!(q_lo > 2.0 && a_lo_b > -1.0 && a_hi_b < 1.0 && a_lo_b < a_hi_b)) return 0;
    int is_pos = (a_lo_b >= 0.0);
    int is_neg = (a_hi_b <= 0.0);
    if (!is_pos && !is_neg) return 0;

    double amax = is_pos ? a_hi_b : (-a_lo_b);
    iv s2_iv = isqrt(sub(pt(1.0), mul(pt(amax), pt(amax))));
    if (!(s2_iv.lo > 0.05)) return 0;

    /* Minimum eta0 = 0.5*acos(a_hi_b); minimum (pi/2 - eta0) = 0.5*acos(-a_lo_b) */
    iv eta0_lo_iv = is_pos ? mul(pt(0.5), iacos01(pt(a_hi_b)))
                           : mul(pt(0.5), sub(PI, iacos01(pt(-a_hi_b))));
    iv gap_top_lo = is_neg ? mul(pt(0.5), iacos01(pt(-a_lo_b)))
                           : mul(pt(0.5), sub(PI, iacos01(pt(a_lo_b))));
    if (!(eta0_lo_iv.lo > 0.01 && gap_top_lo.lo > 0.01)) return 0;

    iv a_lo = mul(pt(4.0), mul(pt(q_lo), pt(s2_iv.lo)));
    iv a13_lo = icbrt(a_lo);
    double k_dec_hi = is_pos ? 1.0 : divp(pt(1.0), pt(s2_iv.lo)).hi;
    double cot_hi = divp(pt(amax), pt(s2_iv.lo)).hi;

    /* Lower bound on cos(eta0) - cos(2*eta0) on [eta0_lo, pi/2]:
     *   cos(2*eta0_lo) = a_hi_b, cos(eta0_lo) = sqrt(0.5*(1 + a_hi_b)) */
    iv g_eta = sub(isqrt(mul(pt(0.5), add(pt(1.0), pt(a_hi_b)))), pt(a_hi_b));
    double g_min = (g_eta.lo < 1.0) ? g_eta.lo : 1.0;
    if (!(g_min > 0.0)) return 0;
    iv p_mid = mul(pt(2.0), mul(pt(q_lo), pt(g_min)));
    iv g_lo = isqrt(pt(p_mid.lo));
    iv g_et = mul(pt(g_lo.lo), mul(pt(0.5), pt(eta0_lo_iv.lo)));
    double dr_ratio_hi = 1e9;
    if (g_et.lo > 0.01) {
        double arg2 = fmin_(40.0, dn1(2.0 * g_et.lo));
        iv e2 = eexp(arg2), em2 = divp(pt(1.0), e2);
        iv sh2 = mul(pt(0.5), sub(e2, em2));
        if (sh2.lo > 0.0) {
            dr_ratio_hi = divp(mul(pt(2.0), pt(g_lo.hi)), mul(pt(sh2.lo), pt(a13_lo.lo))).hi;
        }
    }
    if (!(dr_ratio_hi < 2.0)) return 0;

    double r_norm_hi = up1(mul(pt(0.730), icbrt(pt(k_dec_hi))).hi + dr_ratio_hi);
    double s_max = divp(pt(3.5), pt(a13_lo.lo)).hi;
    double chi_lo = 0.0, chi_hi = 1e9, xz_cert = 10.0;
    for (int it = 0; it < 3; it++) {
        if (!(s_max < gap_top_lo.lo && s_max < 0.5)) return 0;
        double sm2 = up1(s_max * s_max);
        double c1 = dn1(1.0 - up1(sm2 / 6.0));
        if (is_pos) {
            /* cot(2*eta0) >= 0 => sin(2*eta0+s)/sin(2*eta0) >= cos(s) >= 1 - sm2/2! */
            double c2 = dn1(1.0 - up1(0.5 * sm2));
            chi_lo = dn1(c1 * c2);
            chi_hi = fmin_(divp(pt(1.0), pt(s2_iv.lo)).hi, up1(1.0 + up1(cot_hi * s_max)));
        } else {
            /* sin(2*eta0+s) decreasing => chi_hi = 1.0! */
            double c2 = dn1(dn1(1.0 - up1(0.5 * sm2)) - up1(cot_hi * s_max));
            chi_lo = dn1(c1 * c2);
            chi_hi = 1.0;
        }
        if (!(chi_lo > 0.25)) return 0;
        double rtilde = divp(pt(r_norm_hi), icbrt(pt(chi_lo))).hi;
        /* Binary-refine xz where airy_osc_eval(xz, 1, rtilde).hi < 0 */
        double x_lo_s = 1.98, x_hi_s = 2.40;
        iv yv, ypv;
        airy_osc_eval(x_hi_s, 1.0, rtilde, &yv, &ypv);
        int tries = 0;
        while (!(yv.hi < 0.0) && tries < 15) {
            x_lo_s = x_hi_s;
            x_hi_s = up1(x_hi_s + 0.15);
            airy_osc_eval(x_hi_s, 1.0, rtilde, &yv, &ypv);
            tries++;
        }
        if (!(yv.hi < 0.0)) return 0;
        for (int bs = 0; bs < 6; bs++) {
            double xm = 0.5 * (x_lo_s + x_hi_s);
            airy_osc_eval(xm, 1.0, rtilde, &yv, &ypv);
            if (yv.hi < 0.0) x_hi_s = xm; else x_lo_s = xm;
        }
        xz_cert = x_hi_s;
        double sz_hi = divp(pt(xz_cert), mul(icbrt(pt(chi_lo)), pt(a13_lo.lo))).hi;
        if (sz_hi <= s_max) { s_max = up1(sz_hi * 1.001); break; }
        s_max = up1(sz_hi * 1.05);
    }
    if (!(s_max < gap_top_lo.lo && chi_lo > 0.25)) return 0;
    if (!(divp(pt(xz_cert), mul(icbrt(pt(chi_lo)), pt(a13_lo.lo))).hi <= s_max)) return 0;

    iv Az = mul(isqrt(divp(pt(chi_hi), pt(chi_lo))), mul(divp(pt(2.0), pt(3.0)), mul(pt(xz_cert), isqrt(pt(xz_cert)))));
    iv cu = divp(mul(pt(chi_lo), pt(1.984)), icbrt(pt(chi_hi)));
    iv cu32 = mul(pt(cu.lo), isqrt(pt(cu.lo)));
    iv Ez1 = divp(pt(1.0), mul(pt(24.0), pt(cu32.lo)));
    iv Ez2 = divp(pt(1.0), mul(pt(4.0), mul(pt(cu.lo), mul(icbrt(pt(mul(pt(16.0), mul(pt(s2_iv.lo), pt(s2_iv.lo))).lo)), icbrt(isqrt(pt(q_lo)))))));
    iv Ez = add(Ez1, Ez2);
    double c_lo = sub(pt(2.0), mul(divp(pt(2.0), PI), add(pt(Az.hi), pt(Ez.hi)))).lo;
    *c_out = c_lo;
    return (c_lo > -0.3185);
}

static long G_MAX_CELLS = 0;
static long G_MAX_SLABS = 0;
static int  G_MAX_DEPTH = 16;

static int angular_airy_uniform_c_lo(double q_lo, double del_bot, double del_top, double *c_out);
static double advance_confocal_outer_scan_v5(double ma, double mb, double ha, double hb,
                                             double ko_start, double ko_target,
                                             long *slabs_io)
{
    iv W_out_c = pt(W_out_box_hi(ma, hb).hi);
    double k_zero = isqrt(divp(pt(1.0), W_out_c)).lo;
    double ko = (ko_start > k_zero) ? ko_start : k_zero;
    if (ko > ko_target) return ko;

    double mu2_lo = dn1(ma + ha), mu2_hi = up1(mb + hb);
    double eps1_lo = eexp(-up1(2.0 * mb)).lo;
    double eps1_hi = (ma <= 0.0) ? 1.0 : fmin_(1.0, eexp(-dn1(2.0 * ma)).hi);
    double eps2_lo = eexp(-up1(2.0 * mu2_hi)).lo;
    double eps2_hi = fmin_(1.0, eexp(-dn1(2.0 * mu2_lo)).hi);
    iv eps2_box = mk(eps2_lo, eps2_hi);
    iv eps1_lo_sq = mul(pt(eps1_lo), pt(eps1_lo));
    iv eps1_hi_sq = mul(pt(eps1_hi), pt(eps1_hi));
    iv rho_lo = eexp(-up1(hb));
    iv rho_hi = eexp(-dn1(ha));

    rr_mat_t rr_nn, rr_dn;
    int rr_inited = 0;
    double h_dn = (ha > 2.2) ? 2.2 : ha;

    psi_out_prof_t pp;
    int n_my = (ko_target <= 3000.0) ? 64 : ((ko_target <= 7000.0) ? 128 : 192);
    psi_out_prof_init_n(&pp, eps2_lo, ha, n_my);

    double b_min = -eps2_lo;
    double beta_top = 0.5 * pp.U_end[0].lo;
    double beta_tp_start = up1(0.5 * mul(mul(pt(rho_hi.hi), pt(rho_hi.hi)), add(pt(1.0), eps1_hi_sq)).hi);
    double beta_in_lo = dn1(0.5 * mul(mul(pt(rho_lo.lo), pt(rho_lo.lo)), add(pt(1.0), eps1_lo_sq)).lo);

    int ntab = (ko_target <= 1200.0) ? 2048 : ((ko_target <= 3000.0) ? 4096 : ((ko_target <= 10000.0) ? 16384 : 32768));
    int use_exact_psi_out = (eps2_lo > 0.001);
    double beta_psi_exact_cap = 1.0;
    static double b_grid[ntab_MAX + 1], psi_tab[ntab_MAX + 1], f_tab[ntab_MAX + 1];
    static double sq_tab[ntab_MAX + 1], inv_d32_tab[ntab_MAX + 1];
    static unsigned char psi_rdy[ntab_MAX + 1], f_rdy[ntab_MAX + 1];
    /* Non-uniform s = sqrt(beta) grid: eliminates O(1/sqrt(beta)) psi-slope singularity near beta = 0! */
    int n_neg = (b_min < 0.0) ? (ntab / 8) : 0;
    int n_pos = ntab - n_neg;
    for (int k = 0; k <= ntab; k++) {
        double bk;
        if (k <= n_neg && n_neg > 0) {
            bk = (k == 0) ? b_min : ((k == n_neg) ? 0.0 : (b_min * (double)(n_neg - k)) / (double)n_neg);
        } else {
            double t = (double)(k - n_neg) / (double)n_pos;
            bk = (k == ntab) ? beta_top : (beta_top * t * t);
        }
        if (k > 0 && bk < b_grid[k - 1]) bk = b_grid[k - 1];
        if (bk > beta_top) bk = beta_top;
        b_grid[k] = bk;
        psi_rdy[k] = 0;
        f_rdy[k] = 0;
    }
    #define PSI_O_AT(idx) (psi_rdy[idx] ? psi_tab[idx] : (psi_rdy[idx] = 1, psi_tab[idx] = (eps2_lo > 0.025) ? psi_out_lo(&pp, b_grid[idx]) : ((b_grid[idx] <= up1(4.0 * eps2_hi) || (use_exact_psi_out && b_grid[idx] <= beta_psi_exact_cap)) ? fmax_(psi_out_lo(&pp, b_grid[idx]), psi_polar_exact_lo(b_grid[idx], rho_hi.hi)) : psi_polar_exact_lo(b_grid[idx], rho_hi.hi))))
    #define ENSURE_F_O(idx) do { if (!f_rdy[idx]) { \
        precomp_f_aux_v5(b_grid[idx], eps2_box, &f_tab[idx], &sq_tab[idx], &inv_d32_tab[idx]); \
        f_rdy[idx] = 1; \
    } } while (0)

    /* Tiered turning-point Riccati cutoffs (including Riccati across the [B_bulk, 2q cosh 2 mu1] gap when ma >= 0.30!) */
    double dm_gap = (ma >= 0.30) ? fmin_(0.18, 0.5 * (ma - 0.12)) : 0.0;
    double mu_gap_ref = (dm_gap > 0.0) ? dn1(ma - dm_gap) : -1.0;
    double beta_gap_start = 1e300;
    int k_gap_start = ntab_MAX + 1;
    if (mu_gap_ref >= 0.12) {
        /* Need b >= 2q cosh(2*mu_gap_ref) -> beta_out >= eps2_hi * cosh(2*mu_gap_ref) */
        iv emg = eexp(up1(2.0 * mu_gap_ref)), emmg = divp(pt(1.0), emg);
        iv ch2g = mul(pt(0.5), add(emg, emmg));
        beta_gap_start = mul(pt(eps2_hi), ch2g).hi;
        if (beta_gap_start < beta_top) {
            int lo_s = 0, hi_s = ntab; while (lo_s < hi_s) { int m = (lo_s + hi_s) >> 1; if (b_grid[m] < beta_gap_start) lo_s = m + 1; else hi_s = m; } int ks = lo_s;
            if (ks < 0) ks = 0;
            while (ks <= ntab && b_grid[ks] < beta_gap_start) ks++;
            k_gap_start = ks;
        }
    }

    double h_tiers[NTIERS] = {0.30, 0.60, 1.00, 1.50, 2.10, 2.80, 3.60, hb};
    int k_tier[NTIERS];
    for (int t = 0; t < NTIERS; t++) {
        double ht = (h_tiers[t] < ha) ? h_tiers[t] : ha;
        iv em2ht = eexp(-dn1(2.0 * ht)), e2ht = eexp(up1(2.0 * ht));
        double bt = up1(0.5 * add(em2ht, mul(mul(pt(eps2_hi), pt(eps2_hi)), e2ht)).hi);
        if (bt < beta_tp_start) bt = beta_tp_start;
        if (ma < 0.12) {
            iv ch024 = mul(pt(0.5), add(eexp(0.24), eexp(-0.24)));
            double b012 = mul(pt(eps2_hi), ch024).hi;
            if (bt < b012) bt = b012;
        }
        if (bt < beta_top) {
            int lo_s = 0, hi_s = ntab; while (lo_s < hi_s) { int m = (lo_s + hi_s) >> 1; if (b_grid[m] < bt) lo_s = m + 1; else hi_s = m; } int ks = lo_s;
            if (ks < 0) ks = 0;
            while (ks <= ntab && b_grid[ks] < bt) ks++;
            k_tier[t] = ks;
        } else {
            k_tier[t] = ntab_MAX + 1;
        }
    }
    double L_tier[NTIERS];
    for (int t = 0; t < NTIERS; t++) L_tier[t] = 1e9;
    double L_gap = 1e9;

    iv LB = pt(3.0);
    iv lb32 = mul(LB, isqrt(LB));
    int use_inner_D0 = (ma >= 0.28);
    double D0_in_hi = 0.0, tau_bulk_base = 0.0;
    if (use_inner_D0) {
        iv sh2_1 = mul(pt(0.5), sub(pt(1.0), eps1_lo_sq));
        D0_in_hi = mul(LB, icbrt(mul(sh2_1, sh2_1))).hi;
        tau_bulk_base = divp(pt(3.0), mul(mul(pt(8.0), PI), lb32)).hi;
    } else {
        iv e2hb = eexp(up1(2.0 * hb)), em2hb = divp(pt(1.0), e2hb);
        iv sh2_2 = mul(pt(0.5), sub(e2hb, mul(eps1_lo_sq, em2hb)));
        D0_in_hi = mul(LB, icbrt(mul(sh2_2, sh2_2))).hi;
        tau_bulk_base = divp(pt(7.0), mul(mul(pt(24.0), PI), lb32)).hi;
    }

    double ko_last_rr = -1.0, ko_last_tau = -1.0;
    double rr_b[K_RR], rr_f[K_RR], rr_sq[K_RR], rr_inv[K_RR];
    int n_rr = 0;
    double L_tp_all = 1e9;
    double c_ang_b[8] = {-1,-1,-1,-1,-1,-1,-1,-1};
    double sv_b[512], sv_f[512];
    long sv_res[512];

    long local_slabs = 0;
    while (ko <= ko_target) {
        int force_rr = 0;
    retry_o5:
        ;
        double psi_min = PSI_O_AT(0) * ko;
        if (ko < 220.0 && psi_min <= 28.0 && (force_rr || ko_last_rr < 0.0 || ko >= 1.06 * ko_last_rr)) {
            if (!rr_inited) {
                rr_out_init(&rr_nn, eps2_lo, ha, hb, 0);
                rr_out_init(&rr_dn, eps2_lo, h_dn, h_dn, 1);
                rr_inited = 1;
            }
            int dyn_rr = (int)(psi_min + 3.0);
            if (dyn_rr < 4) dyn_rr = 4;
            if (dyn_rr > K_RR) dyn_rr = K_RR;
            int max_rr = force_rr ? K_RR : ((psi_min <= 24.0) ? dyn_rr : 6);
            double bn[K_RR], bd[K_RR];
            int nn = rr_certified_thresholds_cap(&rr_nn, ko, b_min, beta_top, max_rr, bn);
            int nd = rr_certified_thresholds_cap(&rr_dn, ko, b_min, beta_top, max_rr, bd);
            n_rr = (nn > nd) ? nn : nd;
            for (int r = 0; r < n_rr; r++) {
                double bv = -1e300;
                if (r < nn) bv = bn[r];
                if (r < nd && bd[r] > bv) bv = bd[r];
                rr_b[r] = bv;
                precomp_f_aux_v5(bv, eps2_box, &rr_f[r], &rr_sq[r], &rr_inv[r]);
            }
            ko_last_rr = ko;
        }

        double kap_in_lo = mul(pt(ko), pt(rho_lo.lo)).lo;
        iv KIN = pt(kap_in_lo);
        iv k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));

        int bulk_ok = (kap_in_lo > 2.0);
        double tau_bulk = tau_bulk_base;
        if (bulk_ok && use_inner_D0) {
            iv s1 = mul(pt(0.5), sub(pt(1.0), pt(eps1_hi)));
            if (!(s1.lo > 0.0)) bulk_ok = 0;
            else {
                iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
                if (!(w_low.hi < 0.98)) bulk_ok = 0;
                else {
                    double tb_alt = divp(mul(pt(1.5), w_low), PI).hi;
                    if (tb_alt > tau_bulk) tau_bulk = tb_alt;
                }
            }
        }
        double beta_bulk = -1e300;
        int k_bulk_cap = 0;
        double tau_unim[3] = {1e9, 1e9, 1e9};
        int k_unim_cap[3] = {-1, -1, -1};
        {
            double sq_q = sqrt_lo(fmax_(1.0, 0.25 * eps2_lo * ko * ko));
            double c_g = cbrt_hi(up1(up1(rho_hi.hi * rho_hi.hi) / fmax_(1.0, ko)));
            double gap3 = up1(0.8 * c_g * c_g);
            double b_cands[3] = {
                dn1(eps2_lo * (1.0 - fmin_(0.9, 6.0 / sq_q))),
                dn1(eps2_lo * (1.0 - fmin_(0.9, 1.8 / sq_q))),
                dn1(beta_in_lo - gap3)
            };
            for (int iu = 0; iu < 3; iu++) {
                double bu = b_cands[iu];
                if (bu > b_min && bu < beta_in_lo) {
                    double tu = 1e9;
                    if (bulk_unimodal_tau_hi(bu, ko, eps2_lo, eps2_hi, eps1_lo, eps1_hi, rho_lo.lo, rho_hi.hi, &tu)) {
                        int lo_s = 0, hi_s = ntab; while (lo_s < hi_s) { int m = (lo_s + hi_s + 1) >> 1; if (b_grid[m] <= bu) lo_s = m; else hi_s = m - 1; } int ku = lo_s;
                        if (ku < 0) ku = 0;
                        if (ku > ntab) ku = ntab;
                        while (ku > 0 && b_grid[ku] > bu) ku--;
                        if (ku >= 0 && b_grid[ku] <= bu) {
                            k_unim_cap[iu] = ku;
                            tau_unim[iu] = tu;
                        }
                    }
                }
            }
        }
        if (bulk_ok) {
            double shift_b = divp(mul(pt(2.0), mul(pt(D0_in_hi), mul(pt(rho_hi.hi), pt(rho_hi.hi)))), pt(k23.lo)).hi;
            beta_bulk = dn1(beta_in_lo - shift_b);
            if (beta_bulk > b_min) {
                int lo_s = 0, hi_s = ntab; while (lo_s < hi_s) { int m = (lo_s + hi_s + 1) >> 1; if (b_grid[m] <= beta_bulk) lo_s = m; else hi_s = m - 1; } int kc = lo_s;
                if (kc < 0) kc = 0;
                if (kc > ntab) kc = ntab;
                while (kc > 0 && b_grid[kc] > beta_bulk) kc--;
                k_bulk_cap = kc;
            }
        }

        if (force_rr || ko_last_tau < 0.0 || ko >= 1.04 * ko_last_tau) {
            L_tp_all = 1e9;
            double km0_min = mul(pt(ko), pt(eexp(-up1(mu2_hi)).lo)).lo;
            if (km0_min > 0.0) {
                double tb = tau_band_cert_hi(ma, up1(hb + mb), km0_min, 0);
                if (tb < 1e8) L_tp_all = up1(0.5 + tb);
            }
            L_gap = L_tp_all;
            if (k_gap_start <= ntab && mu_gap_ref >= 0.12) {
                double kap_gap_lo = mul(pt(ko), pt(eexp(-up1(hb + mb - mu_gap_ref)).lo)).lo;
                double dmax_gap = up1(mu2_hi - mu_gap_ref);
                double l_rg = 1e9;
                if (tau_tp_best_cert_hi(mu_gap_ref, dmax_gap, kap_gap_lo, &l_rg) && l_rg < L_gap) L_gap = l_rg;
            }
            for (int t = 0; t < NTIERS; t++) {
                L_tier[t] = L_tp_all;
                if (k_tier[t] > ntab) continue;
                double ht = (h_tiers[t] < hb) ? h_tiers[t] : hb;
                double mu_ref = (ma >= 0.12) ? ma : 0.12;
                double m_from_ht = dn1(mu2_lo - ht);
                if (m_from_ht > mu_ref) mu_ref = m_from_ht;
                double kap_ref = mul(pt(ko), pt(eexp(-up1(ht)).lo)).lo;
                double tb_dn = up1(0.5 + tau_band_cert_hi(mu_ref, ht, kap_ref, 1));
                if (tb_dn < L_tier[t]) L_tier[t] = tb_dn;
                double l_ric = 1e9;
                if (tau_tp_best_cert_hi(mu_ref, ht, kap_ref, &l_ric) && l_ric < L_tier[t]) L_tier[t] = l_ric;
            }
            for (int t = NTIERS - 1; t >= 1; t--) {
                if (k_tier[t] <= k_tier[t - 1] && L_tier[t] < L_tier[t - 1]) L_tier[t - 1] = L_tier[t];
            }
            {
                static const double AB[9] = {-0.95, -0.85, -0.65, -0.35, 0.0, 0.35, 0.65, 0.85, 0.95};
                double q_lo_cur = dn1(0.25 * dn1(eps2_lo * dn1(ko * ko)));
                for (int ib = 0; ib < 8; ib++) {
                    double ca = -1.0;
                    c_ang_b[ib] = (q_lo_cur > 15.0 && angular_airy_band_c_lo(q_lo_cur, AB[ib], AB[ib+1], &ca)) ? ca : -1.0;
                }
            }
            ko_last_tau = ko;
        }

        int n_top = (int)(psi_min + 2.0);
        if (n_rr > n_top) n_top = n_rr;

        double inv_ko_hi = up1(1.0 / ko);
        double k2_lo = dn1(ko * ko), k2_hi = up1(ko * ko);
        double q_hi = up1(0.25 * up1(eps2_hi * k2_hi));
        double one_p_q_hi = up1(1.0 + q_hi);
        double sturm_cap_b = (q_hi > 1e-4 && q_hi <= 1600.0) ? up1(24.0 * q_hi + 80.0) : -1.0;

        int ptr_b1 = k_bulk_cap, ptr_b2 = ntab, ptr_gap = ntab;
        int ptr_u[3] = {k_unim_cap[0], k_unim_cap[1], k_unim_cap[2]};
        int ptr_t[NTIERS];
        for (int t = 0; t < NTIERS; t++) ptr_t[t] = ntab;

        long N_tot = 0;
        int nsv = 0;
        for (int n = 0; n < n_top; n++) {
            int have = (n < n_rr) ? 1 : 0;
            double best_b = have ? rr_b[n] : -1e300;
            int ki = -1;

            for (int t = 0; t < NTIERS; t++) {
                if (k_tier[t] <= ntab && ptr_t[t] >= k_tier[t]) {
                    double tt = up1(up1((double)n + L_tier[t]) * inv_ko_hi);
                    if (PSI_O_AT(k_tier[t]) >= tt) {
                        int lo = k_tier[t], hi = ptr_t[t];
                        if (PSI_O_AT(hi) >= tt) lo = hi;
                        else {
                            int step = 1;
                            while (hi - step > lo && PSI_O_AT(hi - step) < tt) { hi -= step; step <<= 1; }
                            if (hi - step > lo) lo = hi - step;
                            while (lo + 1 < hi) {
                                int mid = (lo + hi) >> 1;
                                if (PSI_O_AT(mid) >= tt) lo = mid; else hi = mid;
                            }
                        }
                        ptr_t[t] = lo;
                        if (!have || b_grid[lo] > best_b) { best_b = b_grid[lo]; ki = lo; have = 1; }
                        break;
                    } else {
                        ptr_t[t] = -1;
                    }
                }
            }

            if (k_gap_start <= ntab && L_gap < 1e8 && ptr_gap > ki && ptr_gap >= k_gap_start) {
                double tg = up1(up1((double)n + L_gap) * inv_ko_hi);
                if (PSI_O_AT(k_gap_start) >= tg) {
                    int lo = k_gap_start, hi = ptr_gap;
                    if (PSI_O_AT(hi) >= tg) lo = hi;
                    else {
                        int step = 1;
                        while (hi - step > lo && PSI_O_AT(hi - step) < tg) { hi -= step; step <<= 1; }
                        if (hi - step > lo) lo = hi - step;
                        while (lo + 1 < hi) {
                            int mid = (lo + hi) >> 1;
                            if (PSI_O_AT(mid) >= tg) lo = mid; else hi = mid;
                        }
                    }
                    ptr_gap = lo;
                    if (!have || b_grid[lo] > best_b) { best_b = b_grid[lo]; ki = lo; have = 1; }
                } else {
                    ptr_gap = -1;
                }
            }

            if (L_tp_all < 1e8 && ptr_b2 > ki && ptr_b2 >= 0) {
                double t2 = up1(up1((double)n + L_tp_all) * inv_ko_hi);
                if (PSI_O_AT(0) >= t2) {
                    int lo = 0, hi = ptr_b2;
                    if (PSI_O_AT(hi) >= t2) lo = hi;
                    else {
                        int step = 1;
                        while (hi - step > 0 && PSI_O_AT(hi - step) < t2) { hi -= step; step <<= 1; }
                        if (hi - step > 0) lo = hi - step;
                        while (lo + 1 < hi) {
                            int mid = (lo + hi) >> 1;
                            if (PSI_O_AT(mid) >= t2) lo = mid; else hi = mid;
                        }
                    }
                    ptr_b2 = lo;
                    if (!have || b_grid[lo] > best_b) { best_b = b_grid[lo]; ki = lo; have = 1; }
                } else {
                    ptr_b2 = -1;
                }
            }

            for (int iu = 0; iu < 3; iu++) {
                if (k_unim_cap[iu] >= 0 && ptr_u[iu] > ki && ptr_u[iu] >= 0) {
                    double tb = up1(up1((double)n + tau_unim[iu]) * inv_ko_hi);
                    if (PSI_O_AT(0) >= tb) {
                        int lo = 0, hi = ptr_u[iu];
                        if (PSI_O_AT(hi) >= tb) lo = hi;
                        else {
                            int step = 1;
                            while (hi - step > lo && PSI_O_AT(hi - step) < tb) { hi -= step; step <<= 1; }
                            if (hi - step > lo) lo = hi - step;
                            while (lo + 1 < hi) {
                                int mid = (lo + hi) >> 1;
                                if (PSI_O_AT(mid) >= tb) lo = mid; else hi = mid;
                            }
                        }
                        ptr_u[iu] = lo;
                        if (!have || b_grid[lo] > best_b) { best_b = b_grid[lo]; ki = lo; have = 1; }
                    } else {
                        ptr_u[iu] = -1;
                    }
                }
            }
            if (bulk_ok && k_bulk_cap > 0 && ptr_b1 > ki && ptr_b1 >= 0) {
                double t1 = up1(up1((double)n + tau_bulk) * inv_ko_hi);
                if (PSI_O_AT(0) >= t1) {
                    int lo = 0, hi = ptr_b1;
                    if (PSI_O_AT(hi) >= t1) lo = hi;
                    else {
                        int step = 1;
                        while (hi - step > 0 && PSI_O_AT(hi - step) < t1) { hi -= step; step <<= 1; }
                        if (hi - step > 0) lo = hi - step;
                        while (lo + 1 < hi) {
                            int mid = (lo + hi) >> 1;
                            if (PSI_O_AT(mid) >= t1) lo = mid; else hi = mid;
                        }
                    }
                    ptr_b1 = lo;
                    if (!have || b_grid[lo] > best_b) { best_b = b_grid[lo]; ki = lo; have = 1; }
                } else {
                    ptr_b1 = -1;
                }
            }

            if (!have) break;

            double f_use, sq_use, inv_use;
            if (ki >= 0) {
                ENSURE_F_O(ki);
                f_use = f_tab[ki]; sq_use = sq_tab[ki]; inv_use = inv_d32_tab[ki];
            } else {
                f_use = rr_f[n]; sq_use = rr_sq[n]; inv_use = rr_inv[n];
            }

            double b_lo = 0.0;
            long res = m_analytic_lo(best_b, f_use, sq_use, inv_use, eps2_lo, k2_lo, one_p_q_hi, ko, inv_ko_hi, &b_lo);
            if (best_b <= eps2_lo && best_b >= -eps2_lo) {
                /* alpha = beta / eps in [alpha_lo, alpha_hi] over eps in [eps2_lo, eps2_hi]!
                 * If best_b >= 0: alpha in [best_b/eps2_hi, best_b/eps2_lo]
                 * If best_b <  0: alpha in [best_b/eps2_lo, best_b/eps2_hi]
                 * Take MIN of c_ang_b over all bands overlapped by [alpha_lo, alpha_hi]! */
                static const double AB[9] = {-0.95, -0.85, -0.65, -0.35, 0.0, 0.35, 0.65, 0.85, 0.95};
                double a_l = (best_b >= 0.0) ? dn1(best_b / eps2_hi) : dn1(best_b / eps2_lo);
                double a_h = (best_b >= 0.0) ? up1(best_b / eps2_lo) : up1(best_b / eps2_hi);
                if (a_l >= -0.95 && a_h <= 0.95) {
                    double c_a = 1e9;
                    for (int ib = 0; ib < 8; ib++) {
                        if (a_h >= AB[ib] && a_l <= AB[ib+1]) {
                            if (c_ang_b[ib] < c_a) c_a = c_ang_b[ib];
                        }
                    }
                    if (c_a < 1e8 && c_a > -0.3185) {
                        double arg_a = dn1(dn1(0.5 * dn1(ko * f_use)) + c_a);
                        if (arg_a >= 0.0) {
                            long m_a = 2 * (long)arg_a;
                            if (m_a > res) res = m_a;
                        }
                    }
                }
            }
            N_tot += res;
            if (sturm_cap_b > 0.0 && b_lo >= -2.0 * q_hi && b_lo <= sturm_cap_b && nsv < 512) {
                sv_b[nsv] = best_b; sv_f[nsv] = f_use; sv_res[nsv] = res; nsv++;
            }
        }

        double W_cur = mul(W_out_c, mul(pt(ko), pt(ko))).hi;
        int need_sturm = !((double)N_tot > W_cur);
        if (!need_sturm) {
            double kn = isqrt(divp(pt((double)N_tot), W_out_c)).lo;
            if (kn <= ko_target && kn <= up1(ko * 1.000001)) need_sturm = 1;
        }
        if (need_sturm && nsv > 0) {
            for (int j = 0; j < nsv; j++) {
                long m2 = M_cert_fast_lo(sv_b[j], sv_f[j], eps2_box, ko);
                if (m2 > sv_res[j]) N_tot += (m2 - sv_res[j]);
            }
        }
        if (!((double)N_tot > W_cur)) {
            if (!force_rr && (ko_last_tau < ko || (ko < 220.0 && ko_last_rr < ko && psi_min <= 28.0))) { force_rr = 1; goto retry_o5; }
            break;
        }
        double knext = isqrt(divp(pt((double)N_tot), W_out_c)).lo;
        while (mul(W_out_c, mul(pt(knext), pt(knext))).hi > (double)N_tot) knext = dn1(knext);
        if (knext <= up1(ko * 1.000001) && knext <= ko_target) {
            if (!force_rr && (ko_last_tau < ko || (ko < 220.0 && ko_last_rr < ko && psi_min <= 28.0))) { force_rr = 1; goto retry_o5; }
            break;
        }
        ko = knext;
        (*slabs_io)++;
        if (G_MAX_SLABS > 0 && *slabs_io >= G_MAX_SLABS) break;
        if (++local_slabs > 250000) break;
    }
    return ko;
}

static int find_p5_best_kout0(double ma, double mb, double ha, double hb, double q2max, double *kout0_out);
typedef struct {
    int max_depth;
    double max_kt;
    long hard_slabs;
    int hard_depth;
    double hard_ma, hard_mb, hard_ha, hard_hb, hard_kr, hard_kt;
    long deep_slabs;
    int deep_depth;
    double deep_ma, deep_mb, deep_ha, deep_hb, deep_kr, deep_kt;
    int has_cell;
    double min_cell_kr;
    double min_slack;
    double min_slack_kr;
    double min_slack_kt;
} p5_stats_t;

static p5_stats_t G_STATS;

static void p5_record_leaf(double ma, double mb, double ha, double hb,
                           double kr, double kt, long leaf_slabs, int depth)
{
    if (!(kr > kt)) nfail++;
    double slack = kr - kt;
    if (!G_STATS.has_cell) {
        G_STATS.has_cell = 1;
        G_STATS.min_cell_kr = kr;
        G_STATS.min_slack = slack;
        G_STATS.min_slack_kr = kr;
        G_STATS.min_slack_kt = kt;
    } else {
        if (kr < G_STATS.min_cell_kr) G_STATS.min_cell_kr = kr;
        if (slack < G_STATS.min_slack) {
            G_STATS.min_slack = slack;
            G_STATS.min_slack_kr = kr;
            G_STATS.min_slack_kt = kt;
        }
    }
    if (depth > G_STATS.max_depth) G_STATS.max_depth = depth;
    if (kt > G_STATS.max_kt) G_STATS.max_kt = kt;
    if (leaf_slabs > G_STATS.hard_slabs || (leaf_slabs == G_STATS.hard_slabs && kt > G_STATS.hard_kt)) {
        G_STATS.hard_slabs = leaf_slabs;
        G_STATS.hard_depth = depth;
        G_STATS.hard_ma = ma; G_STATS.hard_mb = mb;
        G_STATS.hard_ha = ha; G_STATS.hard_hb = hb;
        G_STATS.hard_kr = kr; G_STATS.hard_kt = kt;
    }
    if (depth > G_STATS.deep_depth || (depth == G_STATS.deep_depth && leaf_slabs > G_STATS.deep_slabs)) {
        G_STATS.deep_slabs = leaf_slabs;
        G_STATS.deep_depth = depth;
        G_STATS.deep_ma = ma; G_STATS.deep_mb = mb;
        G_STATS.deep_ha = ha; G_STATS.deep_hb = hb;
        G_STATS.deep_kr = kr; G_STATS.deep_kt = kt;
    }
}

static int cert_box_v5_rec2(double ma, double mb, double ha, double hb,
                            double ko_done, double ko_inherited, double q2max, int depth,
                            long *cells, long *slabs)
{
    if (G_MAX_CELLS > 0 && *cells >= G_MAX_CELLS) return 0;
    if (G_MAX_SLABS > 0 && *slabs >= G_MAX_SLABS) return 0;
    double ko_target = ko_inherited;
    if (ko_target <= 0.0 || depth == 0 || (depth <= 8 && (depth % 2 == 0) && ((mb - ma) >= 0.001 || (hb - ha) >= 0.002))) {
        double kt = 1e300;
        if (find_p5_best_kout0(ma, mb, ha, hb, q2max, &kt)) {
            if (ko_target <= 0.0 || kt < ko_target) ko_target = kt;
        }
    }
    if (ko_target <= 0.0) {
        if (depth >= 6 || depth >= G_MAX_DEPTH) return 0;
        if ((mb - ma) >= (hb - ha) && (mb - ma) > 0.02) {
            double mm = 0.5 * (ma + mb);
            return cert_box_v5_rec2(ma, mm, ha, hb, ko_done, -1.0, q2max, depth + 1, cells, slabs)
                && cert_box_v5_rec2(mm, mb, ha, hb, ko_done, -1.0, q2max, depth + 1, cells, slabs);
        } else {
            double hm = 0.5 * (ha + hb);
            return cert_box_v5_rec2(ma, mb, ha, hm, ko_done, -1.0, q2max, depth + 1, cells, slabs)
                && cert_box_v5_rec2(ma, mb, hm, hb, ko_done, -1.0, q2max, depth + 1, cells, slabs);
        }
    }
    if (ko_done > ko_target) {
        (*cells)++;
        p5_record_leaf(ma, mb, ha, hb, ko_done, ko_target, 0, depth);
        return 1;
    }
    long s0 = *slabs;
    double kr = advance_confocal_outer_scan_v5(ma, mb, ha, hb, ko_done, ko_target, slabs);
    long ds = *slabs - s0;
    if (kr > ko_target) {
        (*cells)++;
        p5_record_leaf(ma, mb, ha, hb, kr, ko_target, ds, depth);
        return 1;
    }
    if (G_MAX_CELLS > 0 && *cells >= G_MAX_CELLS) return 0;
    if (G_MAX_SLABS > 0 && *slabs >= G_MAX_SLABS) return 0;
    if (depth >= G_MAX_DEPTH) {
        if (G_MAX_CELLS == 0 && G_MAX_SLABS == 0 && G_MAX_DEPTH >= 16) {
            printf("    FAIL leaf [%.6f,%.6f]x[%.6f,%.6f] kr=%.3f / ko_target=%.3f\n", ma, mb, ha, hb, kr, ko_target);
            fflush(stdout);
        }
        return 0;
    }
    double dw_h = W_out_box_hi(ma, hb).hi - W_out_box_hi(ma, ha).hi;
    double dw_m = W_out_box_hi(ma, hb).hi - W_out_box_hi(mb, hb).hi;
    double e2s = eexp(-dn1(2.0 * (ma + ha))).hi;
    double sc_h = dw_h + 0.25 * (hb - ha) * (e2s + 0.02);
    double sc_m = dw_m + 0.25 * (mb - ma) * (e2s + 0.02);
    if (sc_m > sc_h && (mb - ma) > 0.0002) {
        double mm = 0.5 * (ma + mb);
        return cert_box_v5_rec2(ma, mm, ha, hb, kr, ko_target, q2max, depth + 1, cells, slabs)
            && cert_box_v5_rec2(mm, mb, ha, hb, kr, ko_target, q2max, depth + 1, cells, slabs);
    } else {
        double hm = 0.5 * (ha + hb);
        return cert_box_v5_rec2(ma, mb, ha, hm, kr, ko_target, q2max, depth + 1, cells, slabs)
            && cert_box_v5_rec2(ma, mb, hm, hb, kr, ko_target, q2max, depth + 1, cells, slabs);
    }
}
static int cert_box_v5_rec(double ma, double mb, double ha, double hb,
                           double ko_done, double q2max, int depth,
                           long *cells, long *slabs)
{
    return cert_box_v5_rec2(ma, mb, ha, hb, ko_done, -1.0, q2max, depth, cells, slabs);
}




typedef struct {
    int sec;
    double ma, mb, ha, hb;
    int nm, nh;
} p4_block_t;


/* Zero-libm outward-rounded Angular Airy-Prufer uniform lower bound on c_ang for BOTH N* and D*
 * over b in [-2q*(1-del_bot), 2q*(1-del_top)] at q >= q_lo! */
static int angular_airy_uniform_c_lo(double q_lo, double del_bot, double del_top, double *c_out)
{
    if (!(q_lo > 2.0 && del_bot > 0.0 && del_top > 0.0 && del_bot + del_top < 1.5)) return 0;
    double d_min = (del_bot < del_top) ? del_bot : del_top;
    iv s2_iv = isqrt(mul(pt(d_min), sub(pt(2.0), pt(d_min))));
    if (!(s2_iv.lo > 0.05)) return 0;
    iv one_m_top = sub(pt(1.0), pt(del_top));
    iv one_m_bot = sub(pt(1.0), pt(del_bot));
    iv eta0_lo_iv = mul(pt(0.5), iacos01(one_m_top));
    iv gap_top_lo = mul(pt(0.5), iacos01(one_m_bot));
    if (!(eta0_lo_iv.lo > 0.02 && gap_top_lo.lo > 0.02)) return 0;

    iv a_lo = mul(pt(4.0), mul(pt(q_lo), pt(s2_iv.lo)));
    iv a13_lo = icbrt(a_lo);
    double k_dec_hi = (del_bot >= 1.0) ? 1.0 : divp(pt(1.0), pt(s2_iv.lo)).hi;

    iv g_eta = sub(isqrt(sub(pt(1.0), mul(pt(0.5), pt(del_top)))), one_m_top);
    double g_min = (g_eta.lo < 1.0) ? g_eta.lo : 1.0;
    iv p_mid = mul(pt(2.0), mul(pt(q_lo), pt(g_min)));
    if (!(p_mid.lo > 0.0)) return 0;
    iv g_lo = isqrt(pt(p_mid.lo));
    iv g_et = mul(pt(g_lo.lo), mul(pt(0.5), pt(eta0_lo_iv.lo)));
    double dr_ratio_hi = 1e9;
    if (g_et.lo > 0.01) {
        double arg2 = fmin_(40.0, dn1(2.0 * g_et.lo));
        iv e2 = eexp(arg2), em2 = divp(pt(1.0), e2);
        iv sh2 = mul(pt(0.5), sub(e2, em2));
        if (sh2.lo > 0.0) {
            dr_ratio_hi = divp(mul(pt(2.0), pt(g_lo.hi)), mul(pt(sh2.lo), pt(a13_lo.lo))).hi;
        }
    }
    if (!(dr_ratio_hi < 2.0)) return 0;

    double r_norm_hi = up1(mul(pt(0.730), icbrt(pt(k_dec_hi))).hi + dr_ratio_hi);
    double s_max = divp(pt(3.5), pt(a13_lo.lo)).hi;
    double chi_lo = 0.0, chi_hi = 1e9, xz_cert = 10.0;
    for (int it = 0; it < 3; it++) {
        if (!(s_max < gap_top_lo.lo && s_max < 0.5)) return 0;
        double sm2 = up1(s_max * s_max);
        double cot_hi = divp(pt(1.0), pt(s2_iv.lo)).hi;
        double c1 = dn1(1.0 - up1(sm2 / 6.0));
        double c2 = dn1(dn1(1.0 - up1(0.5 * sm2)) - up1(cot_hi * s_max));
        chi_lo = dn1(c1 * c2);
        chi_hi = fmin_(cot_hi, up1(1.0 + up1(cot_hi * s_max)));
        if (!(chi_lo > 0.25)) return 0;
        double rtilde = divp(pt(r_norm_hi), icbrt(pt(chi_lo))).hi;
        double x_try = 2.35;
        int ok_x = 0;
        for (int k = 0; k < 25; k++) {
            iv yv, ypv;
            airy_osc_eval(x_try, 1.0, rtilde, &yv, &ypv);
            if (yv.hi < 0.0) { ok_x = 1; break; }
            x_try = up1(x_try + 0.08);
        }
        if (!ok_x) return 0;
        xz_cert = x_try;
        double sz_hi = divp(pt(xz_cert), mul(icbrt(pt(chi_lo)), pt(a13_lo.lo))).hi;
        if (sz_hi <= s_max) { s_max = up1(sz_hi * 1.001); break; }
        s_max = up1(sz_hi * 1.05);
    }
    if (!(s_max < gap_top_lo.lo && chi_lo > 0.25)) return 0;
    if (!(divp(pt(xz_cert), mul(icbrt(pt(chi_lo)), pt(a13_lo.lo))).hi <= s_max)) return 0;

    iv Az = mul(isqrt(divp(pt(chi_hi), pt(chi_lo))), mul(divp(pt(2.0), pt(3.0)), mul(pt(xz_cert), isqrt(pt(xz_cert)))));
    iv cu = divp(mul(pt(chi_lo), pt(1.984)), icbrt(pt(chi_hi)));
    iv cu32 = mul(pt(cu.lo), isqrt(pt(cu.lo)));
    iv Ez1 = divp(pt(1.0), mul(pt(24.0), pt(cu32.lo)));
    iv Ez2 = divp(pt(1.0), mul(pt(4.0), mul(pt(cu.lo), mul(icbrt(pt(mul(pt(16.0), mul(pt(s2_iv.lo), pt(s2_iv.lo))).lo)), icbrt(isqrt(pt(q_lo)))))));
    iv Ez = add(Ez1, Ez2);
    double c_lo = sub(pt(2.0), mul(divp(pt(2.0), PI), add(pt(Az.hi), pt(Ez.hi)))).lo;
    *c_out = c_lo;
    return (c_lo > -0.3185);
}

/* Rigorous upper bound on dpsi_ok between turning points mu_a and mu_b (ma <= mu_a < mu_b <= mu2_hi):
 *   (psi(2q cosh 2 mu_a) - psi(2q cosh 2 mu_b)) / ko <= (e^{-mu2_lo} / pi) * (int_{mu_a}^{mu_b} sqrt(cosh 2y - cosh 2 mu_a) dy
 *      + int_{mu_b}^{mu2_hi} (cosh 2 mu_b - cosh 2 mu_a) / (sqrt(cosh 2y - cosh 2 mu_a) + sqrt(cosh 2y - cosh 2 mu_b)) dy) */
static double dpsi_tp_shell_ok_hi(double mu_a, double mu_b, double mu2_lo, double mu2_hi)
{
    if (!(mu_b > mu_a)) return 0.0;
    double top = (mu_b < mu2_hi) ? mu_b : mu2_hi;
    iv ea = eexp(mu_a), ema = divp(pt(1.0), ea);
    iv sh_a = mul(pt(0.5), sub(ea, ema));
    iv sh_a2 = mul(sh_a, sh_a);
    iv eb = eexp(top), emb = divp(pt(1.0), eb);
    iv sh_b = mul(pt(0.5), sub(eb, emb));
    iv sh_b2 = mul(sh_b, sh_b);
    iv diff_sh2 = sub(sh_b2, sh_a2); /* = 0.5*(cosh 2 mu_b - cosh 2 mu_a) */

    double p1 = 0.0;
    {
        const int N1 = 24;
        iv DM = divp(sub(pt(top), pt(mu_a)), pt((double)N1));
        for (int j = 0; j < N1; j++) {
            double y_hi = add(pt(mu_a), mul(pt((double)(j + 1)), pt(DM.hi))).hi;
            iv ey = eexp(y_hi), emy = divp(pt(1.0), ey);
            iv sh_y = mul(pt(0.5), sub(ey, emy));
            iv ra = sub(mul(sh_y, sh_y), pt(sh_a2.lo));
            double rhi = (ra.hi > 0.0) ? sqrt_hi(ra.hi) : 0.0;
            p1 = up1(p1 + mul(pt(rhi), pt(DM.hi)).hi);
        }
    }
    double p2 = 0.0;
    if (mu2_hi > top) {
        const int N2 = 32;
        iv DM = divp(sub(pt(mu2_hi), pt(top)), pt((double)N2));
        for (int j = 0; j < N2; j++) {
            double y_lo = add(pt(top), mul(pt((double)j), pt(DM.lo))).lo;
            iv ey = eexp(y_lo), emy = divp(pt(1.0), ey);
            iv sh_y = mul(pt(0.5), sub(ey, emy));
            iv ra = sub(mul(sh_y, sh_y), pt(sh_a2.hi));
            iv rb = sub(mul(sh_y, sh_y), pt(sh_b2.hi));
            double den = dn1(((ra.lo > 0.0) ? sqrt_lo(ra.lo) : 0.0) + ((rb.lo > 0.0) ? sqrt_lo(rb.lo) : 0.0));
            if (den > 0.0) {
                p2 = up1(p2 + mul(divp(pt(diff_sh2.hi), pt(den)), pt(DM.hi)).hi);
            } else {
                p2 = up1(p2 + mul(isqrt(pt(diff_sh2.hi)), pt(DM.hi)).hi);
            }
        }
    }
    /* Note: sqrt(cosh 2y - cosh 2m) = sqrt(2)*sqrt(sinh^2 y - sinh^2 m), divided by (2*pi) -> 1/(sqrt(2)*pi) ?
     * WAIT CHECK FACTOR!
     * psi(b) = (1/pi) * int sqrt(2q cosh 2y - b) dy / 2?
     * Check: at b = -2q, 2q(cosh 2y + 1) = 4q cosh^2 y, sqrt = 2*sqrt(q)*cosh y = k*cosh y.
     * Integral (1/pi) int sqrt(2q cosh 2y - b) dy = (1/pi) int k cosh y dy = (k/pi)*(sinh mu2 - sinh mu1)
     * Divided by ko = k*e^{mu2}: (e^{-mu2}/pi) * (sinh mu2 - sinh mu1) = (0.5 - sinh(mu1)*e^{-mu2}) / pi!
     * Now check b = 2q cosh 2m: 2q(cosh 2y - cosh 2m) = 4q (sinh^2 y - sinh^2 m) = k^2 (sinh^2 y - sinh^2 m)!
     * Its sqrt is k * sqrt(sinh^2 y - sinh^2 m) (NO extra sqrt(2)!!)!
     * Divided by (pi * ko) = (e^{-mu2} / pi) * int sqrt(sinh^2 y - sinh^2 m) dy! EXACT!! */
    return divp(mul(pt(up1(p1 + p2)), eexp(-dn1(mu2_lo))), PI).hi;
}

/* Upper bound on dpsi_ok for b in [-2q, -2q*(1-del_bot)] U [2q*(1-del_top), 2q]:
 *   psi(-2q) - psi(-2q*(1-del)) = (e^{-mu2}/pi) * int_{ma}^{mu2} (cosh y - sqrt(cosh^2 y - 0.5*del)) dy
 *                               <= (e^{-mu2}/pi) * int_{ma}^{mu2} (0.5*del / cosh y) dy
 *   psi(2q*(1-del)) - psi(2q)   = (e^{-mu2}/pi) * int_{ma}^{mu2} (sqrt(sinh^2 y + 0.5*del) - sinh y) dy
 *                               <= (e^{-mu2}/pi) * int_{ma}^{mu2} min(sqrt(0.5*del), 0.5*del / (2*sinh y)) dy! */
static double dpsi_2q_edges_ok_hi(double ma, double mu2_lo, double mu2_hi, double del_bot, double del_top)
{
    const int NE = 32;
    iv DM = divp(sub(pt(mu2_hi), pt(ma)), pt((double)NE));
    double s_bot = 0.0, s_top = 0.0;
    double hb_val = up1(0.5 * del_bot), ht_val = up1(0.5 * del_top);
    double sq_ht = sqrt_hi(ht_val);
    for (int j = 0; j < NE; j++) {
        double y_lo = add(pt(ma), mul(pt((double)j), pt(DM.lo))).lo;
        iv ey = eexp(y_lo), emy = divp(pt(1.0), ey);
        iv ch_y = mul(pt(0.5), add(ey, emy));
        iv sh_y = mul(pt(0.5), sub(ey, emy));
        /* bottom edge: cosh y - sqrt(cosh^2 y - hb) <= hb / cosh y (actually hb / (cosh y + sqrt(cosh^2 y - hb)) <= hb / ch_y) */
        double fb = divp(pt(hb_val), pt(ch_y.lo)).hi;
        s_bot = up1(s_bot + mul(pt(fb), pt(DM.hi)).hi);
        /* top edge: sqrt(sinh^2 y + ht) - sinh y = ht / (sinh y + sqrt(sinh^2 y + ht)) */
        double den_t = add(pt(sh_y.lo), isqrt(add(mul(sh_y, sh_y), pt(ht_val)))).lo;
        double ft = (den_t > 0.0) ? fmin_(sq_ht, divp(pt(ht_val), pt(den_t)).hi) : sq_ht;
        s_top = up1(s_top + mul(pt(ft), pt(DM.hi)).hi);
    }
    return divp(mul(pt(up1(s_bot + s_top)), eexp(-dn1(mu2_lo))), PI).hi;
}

static double F_prime_v_hi(double v, double eps2_lo)
{
    if (!(v > 0.0)) return 1e300;
    double sum = 0.0;
    for (int j = 0; j < NQ_FAST; j++) {
        double s2_lo = SIN2_CELL[j * (NQUAD / NQ_FAST)].lo;
        double rad_lo = dn1(v + dn1(eps2_lo * s2_lo));
        if (!(rad_lo > 0.0)) return 1e300;
        sum = up1(sum + divp(pt(1.0), isqrt(pt(rad_lo))).hi);
    }
    /* (2/pi) * (pi/(2*NQ_FAST)) = 1/NQ_FAST */
    return divp(pt(sum), pt((double)NQ_FAST)).hi;
}

static double psi_prime_v_lo(double v, double eps2_lo, double eps2_hi, double vh_min)
{
    if (!(v > 0.0 && v < vh_min)) return 0.0;
    /* Lower bound on (1/(2*pi)) int_{mu_tp}^{mu2} dmu / sqrt(eps2 * sinh^2(mu) - v)
     * in u = exp(-(mu2 - mu)) in [sqrt(v) + sqrt(v + eps2), 1]. */
    double u_bot_hi = up1(sqrt_hi(v) + sqrt_hi(up1(v + eps2_hi)));
    if (!(u_bot_hi < 1.0)) return 0.0;
    const int NS = 32;
    iv DU = divp(sub(pt(1.0), pt(u_bot_hi)), pt((double)NS));
    if (!(DU.lo > 0.0)) return 0.0;
    double sum_lo = 0.0;
    /* u * sqrt(0.25*(u - eps2_lo/u)^2 - v) is strictly increasing on [u_bot_hi, 1],
     * so on each subinterval the minimum integrand is at the upper endpoint u_hi. */
    for (int j = 0; j < NS; j++) {
        double u_hi = sub(pt(1.0), mul(pt((double)j), pt(DU.lo))).hi;
        if (u_hi > 1.0) u_hi = 1.0;
        iv U = pt(u_hi);
        iv half_diff = mul(pt(0.5), sub(U, divp(pt(eps2_lo), U)));
        iv p_hi = sub(mul(half_diff, half_diff), pt(v));
        if (p_hi.hi > 0.0) {
            double den_hi = mul(U, isqrt(pt(p_hi.hi))).hi;
            sum_lo = dn1(sum_lo + divp(pt(DU.lo), pt(den_hi)).lo);
        }
    }
    return divp(pt(sum_lo), mul(pt(2.0), PI)).lo;
}

static double psi_prime_top_lo(double l2_d, double eps2_lo, double eps2_hi)
{
    /* Lower bound on psi'(v_h(mu2) - l2_d; eps2) uniformly over ALL eps2 in [eps2_lo, eps2_hi].
     * Using z = sqrt(y^2 - v), psi'(v_h(eps2) - l2_d; eps2)
     *   = (1/(2*pi)) * int_0^{sqrt(l2_d)} dz / sqrt((v_h(eps2) - l2_d + z^2) * (v_h(eps2) + eps2 - l2_d + z^2)),
     * where v_h(eps2) = 0.25*(1 - eps2)^2 <= 0.25*(1 - eps2_lo)^2 = vh_max,
     * and v_h(eps2) + eps2 = 0.25*(1 + eps2)^2 <= 0.25*(1 + eps2_hi)^2 = vp_max. */
    if (!(l2_d > 0.0)) return 0.0;
    double vh_max = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_lo)), sub(pt(1.0), pt(eps2_lo)))).hi;
    double vp_max = mul(pt(0.25), mul(add(pt(1.0), pt(eps2_hi)), add(pt(1.0), pt(eps2_hi)))).hi;
    double base1_hi = sub(pt(vh_max), pt(l2_d)).hi;
    double base2_hi = sub(pt(vp_max), pt(l2_d)).hi;
    if (!(base1_hi > 0.0 && base2_hi > 0.0)) return 0.0;
    double z_max_lo = sqrt_lo(l2_d);
    if (!(z_max_lo > 0.0)) return 0.0;
    const int NS = 16;
    iv DZ = divp(pt(z_max_lo), pt((double)NS));
    if (!(DZ.lo > 0.0)) return 0.0;
    double sum_lo = 0.0;
    for (int j = 0; j < NS; j++) {
        double z_hi = mul(pt((double)(j + 1)), pt(DZ.lo)).hi;
        double z2_hi = up1(z_hi * z_hi);
        double d1_hi = up1(base1_hi + z2_hi);
        double d2_hi = up1(base2_hi + z2_hi);
        double den_hi = isqrt(mul(pt(d1_hi), pt(d2_hi))).hi;
        sum_lo = dn1(sum_lo + divp(pt(DZ.lo), pt(den_hi)).lo);
    }
    return divp(pt(sum_lo), mul(pt(2.0), PI)).lo;
}

static int find_p5_unified_kout0(double ma, double mb, double ha, double hb, double *kout0_out)
{
    double mu2_lo = dn1(ma + ha), mu2_hi = up1(mb + hb);
    double eps1_lo = eexp(-up1(2.0 * mb)).lo;
    double eps1_hi = (ma <= 0.0) ? 1.0 : fmin_(1.0, eexp(-dn1(2.0 * ma)).hi);
    double eps2_lo = eexp(-up1(2.0 * mu2_hi)).lo;
    double eps2_hi = fmin_(1.0, eexp(-dn1(2.0 * mu2_lo)).hi);
    iv eps2_box = mk(eps2_lo, eps2_hi);
    iv rho_lo = eexp(-up1(hb)), rho_hi = eexp(-dn1(ha));

    double F2_ok_lo = divp(pt(I_norm(eps2_box, 0.0).lo), PI).lo;
    iv I_ma_iv = mul(I_norm(mk(eexp(-up1(2.0 * ma)).lo, eps1_hi), 0.0), eexp(dn1(ma)));
    double F1_ok_lo = divp(mul(pt(I_ma_iv.lo), eexp(-up1(mu2_hi))), PI).lo;

    double psi_tot_ok_hi = divp(pt(0.5), PI).hi;
    {
        iv ema = eexp(ma), emma = divp(pt(1.0), ema);
        iv sh_ma = mul(pt(0.5), sub(ema, emma));
        /* Exact box max of (0.5*(1 - eps2) - sinh(mu1)*exp(-mu2)) / pi at (ma, mu2_hi) */
        double pt2 = divp(sub(mul(pt(0.5), sub(pt(1.0), pt(eps2_lo))),
                              mul(pt(sh_ma.lo), eexp(-up1(mu2_hi)))), PI).hi;
        if (pt2 > 0.0 && pt2 < psi_tot_ok_hi) psi_tot_ok_hi = pt2;
    }
    double dpsi_2q_ok_hi;
    {
        /* Exact box max of exp(-mu2)*(exp(-mu1) - exp(-mu2))/pi */
        double c_hi = eexp(-dn1(ma)).hi;
        double u_lo = eexp(-up1(mu2_hi)).lo;
        double u_hi = eexp(-dn1(mu2_lo)).hi;
        double half_c = 0.5 * c_hi;
        double val_hi = (u_hi <= half_c) ? mul(pt(u_hi), sub(pt(c_hi), pt(u_hi))).hi
                      : ((u_lo >= half_c) ? mul(pt(u_lo), sub(pt(c_hi), pt(u_lo))).hi
                                          : mul(pt(0.25), mul(pt(c_hi), pt(c_hi))).hi);
        dpsi_2q_ok_hi = divp(pt(val_hi), PI).hi;
    }
    double dpsi_edges_15 = dpsi_2q_edges_ok_hi(ma, mu2_lo, mu2_hi, 0.15, 0.15);
    double vh_min = mul(pt(0.25), mul(sub(pt(1.0), pt(eps2_hi)), sub(pt(1.0), pt(eps2_hi)))).lo;
    if (!(vh_min > 0.0)) return 0;

    double bulk_saw_c_in = sawtooth_bulk_coeff_hi(mk(eps1_lo, eps1_hi), dn1(ha));
    double sh2_2_in_hi = mul(pt(0.5), sub(eexp(up1(2.0 * hb)), mul(mul(pt(eps1_lo), pt(eps1_lo)), eexp(-up1(2.0 * hb))))).hi;
    double F_2q_ok_hi = divp(mul(pt(4.0), isqrt(pt(eps2_hi))), PI).hi;
    double dF_2q_B1_ok_hi = 0.0;
    if (mb > 0.0) {
        iv e_mb = eexp(mb), em_mb = divp(pt(1.0), e_mb);
        iv sh_mb = mul(pt(0.5), sub(e_mb, em_mb));
        double sh_mb_hi = sh_mb.hi, sh_mb2 = up1(sh_mb_hi * sh_mb_hi), s_df = 0.0;
        for (int j = 0; j < NQUAD; j++) {
            double s2_lo = SIN2_CELL[j].lo;
            double term = (s2_lo > 0.0) ? fmin_(sh_mb_hi, divp(pt(sh_mb2), add(isqrt(add(pt(sh_mb2), pt(s2_lo))), isqrt(pt(s2_lo)))).hi) : sh_mb_hi;
            s_df = up1(s_df + term);
        }
        dF_2q_B1_ok_hi = mul(divp(QUAD_W, PI), mul(pt(s_df), eexp(-dn1(mu2_lo)))).hi;
    }

    double cands[7] = {0.03, 0.07, 0.13, 0.22, 0.36, 0.55, 0.85};
    double best_ko = 1e300;

    for (int ic = 0; ic < 7; ic++) {
        double mu_cut = mb + cands[ic];
        if (!(mu_cut > mb && mu_cut < mu2_lo - 0.01)) continue;
        iv e_cut = eexp(mu_cut), em_cut = divp(pt(1.0), e_cut);
        iv sh_cut = mul(pt(0.5), sub(e_cut, em_cut));
        iv sh_cut3 = mul(sh_cut, mul(sh_cut, sh_cut));
        if (!(sh_cut3.lo > 0.0)) continue;

        iv eps_cut_iv = mk(eexp(-up1(2.0 * mu_cut)).lo, eexp(-dn1(2.0 * mu_cut)).hi);
        iv I_cut_iv = mul(I_norm(eps_cut_iv, 0.0), e_cut);
        double dI_sliv_ok_hi = divp(mul(pt(fmax_(0.0, sub(I_cut_iv, I_ma_iv).hi)), eexp(-dn1(mu2_lo))), PI).hi;
        double dpsi_sliv2q_hi = 0.0;
        {
            iv sh_a2 = mul(sh_cut, sh_cut);
            double u_top = fmin_(mu_cut, mu2_hi);
            double p1 = 0.0;
            if (u_top > ma) {
                iv ch_u = mul(pt(0.5), add(eexp(u_top), eexp(-u_top)));
                iv ch_a = mul(pt(0.5), add(eexp(ma), eexp(-ma)));
                p1 = fmax_(0.0, sub(ch_u, ch_a).hi);
            }
            double p2 = 0.0;
            if (mu2_hi > mu_cut) {
                const int NP = 32;
                iv DM = divp(sub(pt(mu2_hi), pt(mu_cut)), pt((double)NP));
                for (int j = 0; j < NP; j++) {
                    double m_lo = add(pt(mu_cut), mul(pt((double)j), pt(DM.lo))).lo;
                    iv em = eexp(m_lo), emm = divp(pt(1.0), em);
                    iv sh_m = mul(pt(0.5), sub(em, emm));
                    iv ra = sub(mul(sh_m, sh_m), pt(sh_a2.hi));
                    double rlo = (ra.lo > 0.0) ? sqrt_lo(ra.lo) : 0.0;
                    iv fh = divp(pt(sh_a2.hi), add(pt(sh_m.lo), pt(rlo)));
                    p2 = up1(p2 + mul(pt(fh.hi), pt(DM.hi)).hi);
                }
            }
            dpsi_sliv2q_hi = divp(mul(pt(up1(p1 + p2)), eexp(-dn1(mu2_lo))), PI).hi;
        }

        double vcut_min = mul(eexp(-up1(2.0 * mu2_hi)), mul(pt(sh_cut.lo), pt(sh_cut.lo))).lo;
        if (!(vcut_min > 0.0 && vcut_min < vh_min)) continue;

        /* Precompute saw_tp_hi ko-independent part: sum of (1/8) * Fp(cur) / psi_p_lo(nxt) * (ko) */
        double saw_tp_c1_over_ko = 0.0;
        double cur_v_top = vcut_min;
        {
            double cur_v = vcut_min;
            while (up1(2.0 * cur_v) < 0.85 * vh_min) {
                double nxt_v = dn1(2.0 * cur_v);
                double fp = F_prime_v_hi(cur_v, eps2_lo);
                double psip = psi_prime_v_lo(nxt_v, eps2_lo, eps2_hi, vh_min);
                if (!(psip > 0.0 && fp < 1e100)) { saw_tp_c1_over_ko = 1e300; break; }
                saw_tp_c1_over_ko = up1(saw_tp_c1_over_ko + divp(pt(fp), mul(pt(8.0), pt(psip))).hi);
                cur_v = nxt_v;
            }
            cur_v_top = cur_v;
        }
        double fp_cur_top = F_prime_v_hi(cur_v_top, eps2_lo);

        double vdc_mus[12];
        int nvdc = 0;
        vdc_mus[nvdc++] = -1.0;
        double v_frac[4] = {0.35, 0.55, 0.72, 0.86};
        for (int ivt = 0; ivt < 4; ivt++) {
            double mv = mu_cut + v_frac[ivt] * (mu2_lo - mu_cut);
            if (mv < mu2_lo - 0.08 && mv > 0.40 && (nvdc == 1 || mv > vdc_mus[nvdc - 1] + 0.08))
                vdc_mus[nvdc++] = mv;
        }

        double dmax_tp = up1(mu2_hi - mu_cut);
        double dmax_sliv = up1(mu2_hi - ma);


        typedef struct {
            double ko;
            int ric_ok, nbulk;
            double l_ric, tb_sliv, E_tp_mid;
            double tau_cands[2], df_cands[2];
        } ko_memo_t;
        ko_memo_t memo[128];
        int nmemo = 0;
        static const int DEG_IDX[3] = {0, 2, 4};
        for (int ivm = 0; ivm < nvdc; ivm++) {
            double mu_vdc = vdc_mus[ivm];
            double dpsi_pt_shell = (mu_vdc > mu_cut) ? dpsi_tp_shell_ok_hi(mu_cut, mu_vdc, mu2_lo, mu2_hi) : 0.0;
            int ndeg = (mu_vdc < 0.0) ? 1 : 3;
            for (int ivd = 0; ivd < ndeg; ivd++) {
            const vaaler_deg_t *vd = &V_DEGS[DEG_IDX[ivd]];

            double lo = 40.0, hi = 80.0;
            int fnd = 0;
            for (int p = 0; p < 30; p++) {
                double ko = (p < 18) ? hi : (0.5 * (lo + hi)); if (p < 18 && hi >= best_ko) { if (lo >= best_ko) break; hi = best_ko; ko = hi; }
                int ok_g = 0;
                double kap_in_lo = mul(pt(ko), pt(rho_lo.lo)).lo;
                double k_lo = mul(pt(ko), eexp(-up1(mu2_hi))).lo;
                double kap_cut_lo = mul(pt(k_lo), pt(e_cut.lo)).lo;
                double q_lo = dn1(0.25 * dn1(eps2_lo * dn1(ko * ko)));

                int mi = -1;
                for (int m_i = 0; m_i < nmemo; m_i++) {
                    if (memo[m_i].ko == ko) { mi = m_i; break; }
                }
                double l_ric = 1e9, tb_sliv = 1e9, E_tp_mid = 2.6370;
                int ric_ok = 0, nbulk = 0;
                double tau_cands[2], df_cands[2];
                if (mi >= 0) {
                    ric_ok = memo[mi].ric_ok;
                    l_ric = memo[mi].l_ric;
                    tb_sliv = memo[mi].tb_sliv;
                    E_tp_mid = memo[mi].E_tp_mid;
                    nbulk = memo[mi].nbulk;
                    for (int k = 0; k < nbulk; k++) { tau_cands[k] = memo[mi].tau_cands[k]; df_cands[k] = memo[mi].df_cands[k]; }
                } else {
                    ric_ok = (kap_cut_lo > 4.0) && tau_tp_best_cert_hi(mu_cut, dmax_tp, kap_cut_lo, &l_ric);
                    tb_sliv = (k_lo > 0.1) ? tau_band_cert_hi(ma, dmax_sliv, k_lo, 0) : 1e9;
                    if (ric_ok && tb_sliv < 1e4) {
                        if (ma > 0.0) {
                            iv LB = pt(3.0), lb32 = mul(LB, isqrt(LB));
                            iv sh2_1 = mul(pt(0.5), sub(pt(1.0), mul(pt(eps1_lo), pt(eps1_lo))));
                            double D0_in = mul(LB, icbrt(mul(sh2_1, sh2_1))).hi;
                            iv KIN = pt(kap_in_lo), k13 = icbrt(KIN), k23 = mul(pt(k13.lo), pt(k13.lo));
                            iv one_p_e1 = add(pt(1.0), pt(eps1_lo));
                            iv s1 = mul(pt(0.5), sub(pt(1.0), pt(eps1_hi)));
                            if (kap_in_lo > 2.0 && s1.lo > 0.0 && mul(mul(pt(0.25), mul(one_p_e1, one_p_e1)), k23).lo > D0_in) {
                                iv w_low = divp(mul(SQRT2, pt(eps1_hi)), mul(mul(pt(2.0), KIN), mul(s1, mul(s1, s1))));
                                if (w_low.hi < 0.90) {
                                    tau_cands[nbulk] = fmax_(divp(pt(3.0), mul(mul(pt(8.0), PI), lb32)).hi,
                                                             divp(mul(pt(1.5), w_low), PI).hi);
                                    iv Db_k2 = divp(pt(D0_in), pt(k23.lo));
                                    double sq_Db = isqrt(Db_k2).hi;
                                    iv s0 = sh_norm(mk(eps1_lo, eps1_hi), 0.0);
                                    iv s0_2 = mul(s0, s0);
                                    double f_sum_hi = 0.0;
                                    for (int j = 0; j < NQ_FAST; j++) {
                                        double s2_lo = SIN2_CELL[j * (NQUAD / NQ_FAST)].lo;
                                        double u_lo = add(s0_2, mul(pt(eps1_lo), pt(s2_lo))).lo;
                                        double term = sq_Db;
                                        if (u_lo > Db_k2.hi) {
                                            double den = dn1(sqrt_lo(u_lo) + sqrt_lo(dn1(u_lo - Db_k2.hi)));
                                            if (den > 0.0) {
                                                double alt = divp(Db_k2, pt(den)).hi;
                                                if (alt < term) term = alt;
                                            }
                                        } else if (u_lo > 0.0) {
                                            double alt = divp(Db_k2, isqrt(pt(u_lo))).hi;
                                            if (alt < term) term = alt;
                                        }
                                        f_sum_hi = up1(f_sum_hi + term);
                                    }
                                    df_cands[nbulk] = mul(pt(rho_hi.hi), mul(divp(pt(QW_FAST.hi), PI), pt(f_sum_hi))).hi;
                                    nbulk++;
                                }
                            }
                        }
                        if (q_lo > 16.0) {
                            double sq_q = sqrt_lo(q_lo);
                            double del_bk = fmin_(0.40, up1(4.0 / sq_q));
                            double b_bk = dn1(eps2_lo * dn1(1.0 - del_bk));
                            double tu = 1e9;
                            if (bulk_unimodal_tau_hi(b_bk, ko, eps2_lo, eps2_hi, eps1_lo, eps1_hi, rho_lo.lo, rho_hi.hi, &tu)) {
                                double f_bk_lo = F_tp_trap_lo(b_bk, eps2_box);
                                double df1 = fmax_(0.0, up1(F_2q_ok_hi - f_bk_lo));
                                double df2 = isqrt(mul(pt(2.0), sub(pt(eps2_hi), pt(b_bk)))).hi;
                                tau_cands[nbulk] = tu;
                                df_cands[nbulk] = up1(((df1 < df2) ? df1 : df2) + dF_2q_B1_ok_hi);
                                nbulk++;
                            }
                        }
                        double c_ang = -1.0;
                        if (q_lo > 40.0 && angular_airy_uniform_c_lo(q_lo, 0.15, 0.15, &c_ang)) {
                            double em = up1(2.0 - dn1(2.0 * c_ang));
                            if (em < E_tp_mid) E_tp_mid = em;
                        }
                    }
                    if (nmemo < 128) {
                        memo[nmemo].ko = ko; memo[nmemo].ric_ok = ric_ok; memo[nmemo].l_ric = l_ric;
                        memo[nmemo].tb_sliv = tb_sliv; memo[nmemo].E_tp_mid = E_tp_mid; memo[nmemo].nbulk = nbulk;
                        for (int k = 0; k < nbulk; k++) { memo[nmemo].tau_cands[k] = tau_cands[k]; memo[nmemo].df_cands[k] = df_cands[k]; }
                        nmemo++;
                    }
                }
                iv w_ang = (k_lo > 0.0) ? divp(pt(1.0), mul(pt(4.0), mul(pt(k_lo), pt(sh_cut3.lo)))) : pt(1e9);
                if (ric_ok && tb_sliv < 1e4 && w_ang.hi < 0.45 && saw_tp_c1_over_ko < 1e100) {

                    double L_sliv = up1(0.5 + tb_sliv);
                    iv c_tp = sub(pt(0.5), pt(l_ric));
                    if (nbulk > 0 && c_tp.lo > 0.0) {
                        iv delta_ang = divp(mul(pt(7.0), w_ang), mul(pt(3.0), PI));
                        iv ER_pt = add(pt(1.0), mul(pt(2.0), delta_ang));
                        iv delta_ang_vdc = delta_ang;
                        if (mu_vdc > mu_cut) {
                            iv e_vdc = eexp(mu_vdc), em_vdc = divp(pt(1.0), e_vdc);
                            iv sh_vdc = mul(pt(0.5), sub(e_vdc, em_vdc));
                            iv sh_vdc3 = mul(sh_vdc, mul(sh_vdc, sh_vdc));
                            if (sh_vdc3.lo > 0.0 && k_lo > 0.0) {
                                iv w_vdc = divp(pt(1.0), mul(pt(4.0), mul(pt(k_lo), pt(sh_vdc3.lo))));
                                if (w_vdc.hi < w_ang.hi) delta_ang_vdc = divp(mul(pt(7.0), w_vdc), mul(pt(3.0), PI));
                            }
                        }
                        iv ER_base = (mu_vdc < 0.0) ? ER_pt : add(pt(vd->two_CN_hi), mul(mul(pt(4.0), PI), mul(pt(vd->sum_jc_hi), delta_ang_vdc)));
                        if (mu_vdc >= 0.0 && ER_base.hi > ER_pt.hi) ER_base = ER_pt;

                        double E_tp_edg = 2.6370;
                        double dpsi_mid = fmax_(0.0, dpsi_2q_ok_hi);
                        iv e_mid_ex = pt(fmax_(0.0, sub(pt(E_tp_mid), pt(ER_base.lo)).hi));
                        iv e_edg_ex = pt(fmax_(0.0, sub(pt(E_tp_edg), pt(E_tp_mid)).hi));
                        iv e_sl_ex  = pt(fmax_(0.0, sub(E_ANG, pt(ER_base.lo)).hi));
                        iv e_sh_ex  = (mu_vdc > mu_cut) ? pt(fmax_(0.0, sub(ER_pt, pt(ER_base.lo)).hi)) : pt(0.0);
                        iv ang_cost = add(mul(ER_base, pt(psi_tot_ok_hi)),
                                          add(add(mul(e_mid_ex, pt(dpsi_mid)), mul(e_edg_ex, pt(dpsi_edges_15))),
                                              add(mul(e_sl_ex, pt(dpsi_sliv2q_hi)), mul(e_sh_ex, pt(dpsi_pt_shell)))));

                        double endp_hi = divp(add(mul(pt(up1(4.0 + 2.0 * L_sliv)), E_ANG),
                                                  pt((mu_vdc < 0.0) ? 0.0 : (4.0 * vd->two_qmax_hi))), pt(ko)).hi;
                        double saw_bulk_hi = mul(pt(bulk_saw_c_in), isqrt(divp(pt(rho_hi.hi), pt(ko)))).hi;
                        double saw_tp_hi = divp(pt(saw_tp_c1_over_ko), pt(ko)).hi;
                        {
                            /* Top piece [cur_v_top, v_h(mu2)] split at v_cut2(mu2) = v_h(mu2) - l2_d */
                            double fp_top_hi = F_prime_v_hi(dn1(0.5 * vh_min), eps2_lo);
                            double A_n = 0.5 * fp_top_hi;
                            double B_n = (3.14159265 * 0.5 * fp_cur_top) / (8.0 * ko);
                            double cr = cbrt_seed(B_n / (2.0 * A_n));
                            double l2_d = fmin_(dn1(0.5 * (vh_min - cur_v_top)), fmax_(1e-30, cr * cr));
                            if (l2_d > 0.0) {
                                double v_cut2 = dn1(vh_min - l2_d);
                                double fp_v2 = F_prime_v_hi(v_cut2, eps2_lo);
                                double psip_v2 = psi_prime_top_lo(l2_d, eps2_lo, eps2_hi);
                                double sl2 = mul(pt(0.5), mul(pt(fp_v2), pt(l2_d))).hi;
                                double bon = (psip_v2 > 0.0) ? divp(pt(fp_cur_top), mul(pt(8.0), mul(pt(ko), pt(psip_v2)))).hi : 1e300;
                                saw_tp_hi = up1(saw_tp_hi + up1(sl2 + bon));
                            } else {
                                saw_tp_hi = 1e300;
                            }
                        }
                        double vdc_tp_hi = (mu_vdc < 0.0) ? 0.0 : vaaler_vdc_outer_deg_hi(vd, mu_vdc, mu2_lo, ko);

                        for (int ib = 0; ib < nbulk; ib++) {
                            double tau_bulk = tau_cands[ib], df_tr = df_cands[ib];
                            iv c_bulk = sub(pt(0.5), pt(tau_bulk));
                            if (!(c_bulk.lo >= c_tp.hi)) continue;
                            iv pos_main = add(mul(c_tp, pt(F2_ok_lo)), mul(sub(c_bulk, pt(c_tp.hi)), pt(F1_ok_lo)));
                            iv sliv_pen = add(mul(add(pt(c_tp.hi), pt(tb_sliv)), pt(dI_sliv_ok_hi)),
                                              mul(add(pt(c_bulk.hi), pt(tb_sliv)), pt(df_tr)));
                            iv perim = sub(sub(pos_main, sliv_pen), ang_cost);
                            if (perim.lo > 0.0) {
                                double saw_s1 = up1(0.5 * up1(df_tr + dI_sliv_ok_hi));
                                double saw_s2 = up1(0.5 * df_tr + mul(pt(rho_hi.hi), pt(sawtooth_band_term_hi(mk(eps1_lo, eps1_hi), dn1(ha), sh2_2_in_hi, kap_in_lo))).hi);
                                double saw_sliv_hi = (saw_s1 < saw_s2) ? saw_s1 : saw_s2;
                                double tot_err = up1(up1(endp_hi + saw_bulk_hi) + up1(up1(saw_sliv_hi + saw_tp_hi) + vdc_tp_hi));
                                if (dn1(perim.lo - tot_err) >= 0.0) { ok_g = 1; break; }
                            }
                        }
                    }
                }
                if (p < 18) { if (ok_g) { fnd = 1; p = 17; } else { lo = hi; hi *= 2.0; } }
                else { if (ok_g) hi = ko; else lo = ko; }
            }
            if (fnd && hi < best_ko) best_ko = hi;
            }
        }
    }
    if (!(best_ko < 1e200)) return 0;
    *kout0_out = best_ko;
    return 1;
}

static int find_p5_best_kout0(double ma, double mb, double ha, double hb, double q2max, double *kout0_out)
{
    double best = 1e300, t = 1e300;
    {
        iv eps1_box = mk(eexp(-up1(2.0 * mb)).lo, (ma <= 0.0) ? 1.0 : fmin_(1.0, eexp(-dn1(2.0 * ma)).hi));
        s4_ctx_t c_in;
        s4_ctx_init(&c_in, ma, mb, 0, eps1_box, ha, hb);
        double k0_in = 0.0;
        if (s4_monotone_only_k0(&c_in, &k0_in)) {
            double ko4 = mul(pt(k0_in), eexp(up1(hb))).hi;
            if (ko4 < best) best = ko4;
        }
    }
    if (best > 2000.0 && find_p5_unified_kout0(ma, mb, ha, hb, &t) && t < best) best = t;
    if (best > 8000.0 && find_p4_decoupled_outer_kout0(ma, ha, hb, &t) && t < best) best = t;
    (void)q2max;
    if (!(best < 1e200)) return 0;
    *kout0_out = best;
    return 1;
}



typedef struct {
    int sid;
    double ma, mb, ha, hb;
    int nm, nh;
} p5_strip_t;

static const p5_strip_t P5_STRIPS[13] = {
    { 1, 0.000, 0.075, 0.150, 1.200, 8, 32},
    { 2, 0.000, 0.075, 1.200, 4.070, 6, 32},
    { 3, 0.075, 0.150, 0.150, 1.200, 8, 32},
    { 4, 0.075, 0.150, 1.200, 4.000, 6, 32},
    { 5, 0.150, 0.250, 0.164, 1.200, 8, 32},
    { 6, 0.150, 0.250, 1.200, 3.950, 6, 32},
    { 7, 0.250, 0.350, 0.164, 1.200, 8, 32},
    { 8, 0.250, 0.350, 1.200, 3.650, 6, 32},
    { 9, 0.350, 0.425, 0.224, 3.200, 6, 32},
    {10, 0.425, 0.500, 0.307, 3.200, 6, 32},
    {11, 0.500, 0.550, 0.589, 3.000, 4, 24},
    {12, 0.550, 0.650, 0.699, 3.000, 6, 24},
    {13, 0.650, 0.750, 1.449, 2.600, 6, 16},
};

static int run_strip_range(const p5_strip_t *st, int ih0, int ih1, double q2max,
                           long *out_cells, long *out_slabs)
{
    long cells = 0, slabs = 0, n_ok = 0, n_tot = 0;
    for (int im = 0; im < st->nm; im++) {
        double a = st->ma + ((st->mb - st->ma) * (double)im) / (double)st->nm;
        double b = (im == st->nm - 1) ? st->mb : (st->ma + ((st->mb - st->ma) * (double)(im + 1)) / (double)st->nm);
        for (int ih = ih0; ih < ih1; ih++) {
            double h0 = st->ha + ((st->hb - st->ha) * (double)ih) / (double)st->nh;
            double h1 = (ih == st->nh - 1) ? st->hb : (st->ha + ((st->hb - st->ha) * (double)(ih + 1)) / (double)st->nh);
            long c = 0, sl = 0;
            int ok = cert_box_v5_rec(a, b, h0, h1, 0.0, q2max, 0, &c, &sl);
            cells += c; slabs += sl; n_tot++;
            if (ok) n_ok++; else nfail++;
        }
    }
    *out_cells = cells;
    *out_slabs = slabs;
    return (n_ok == n_tot) ? 1 : 0;
}

int main(int argc, char **argv)
{
    /* Silence unused legacy Stage 4 helper references cleanly without altering math */
    (void)find_p4_best_kout0;
    (void)lo9;
    (void)hi9;

    init_core();
    init_f_secant();
    init_p4_tables();
    double q2max = vaaler_2qmax_cert();
    memset(&G_STATS, 0, sizeof(G_STATS));

    if (argc >= 6 && strcmp(argv[1], "--box") == 0) {
        double ma = atof(argv[2]), mb = atof(argv[3]), ha = atof(argv[4]), hb = atof(argv[5]);
        for (int ai = 6; ai + 1 < argc; ai += 2) {
            if (strcmp(argv[ai], "--max-cells") == 0) G_MAX_CELLS = atol(argv[ai + 1]);
            else if (strcmp(argv[ai], "--max-slabs") == 0) G_MAX_SLABS = atol(argv[ai + 1]);
            else if (strcmp(argv[ai], "--max-depth") == 0) G_MAX_DEPTH = atoi(argv[ai + 1]);
        }
        long cells = 0, slabs = 0;
        int ok = cert_box_v5_rec(ma, mb, ha, hb, 0.0, q2max, 0, &cells, &slabs);
        if (!ok) nfail++;
        uint64_t kr_bits = 0, kt_bits = 0, mkr_bits = 0, skr_bits = 0, skt_bits = 0;
        memcpy(&kr_bits, &G_STATS.hard_kr, 8);
        memcpy(&kt_bits, &G_STATS.hard_kt, 8);
        memcpy(&mkr_bits, &G_STATS.min_cell_kr, 8);
        memcpy(&skr_bits, &G_STATS.min_slack_kr, 8);
        memcpy(&skt_bits, &G_STATS.min_slack_kt, 8);
        printf("BOX [%.12f,%.12f]x[%.12f,%.12f] ok=%d cells=%ld slabs=%ld max_depth=%d max_kt=%.9f hard_kr=%.9f(hex=%016llx) hard_kt=%.9f(hex=%016llx) min_cell_kr=%.9f(hex=%016llx) min_slack_kr=%.9f(hex=%016llx) min_slack_kt=%.9f(hex=%016llx) nfail=%ld\n",
               ma, mb, ha, hb, ok, cells, slabs, G_STATS.max_depth, G_STATS.max_kt,
               G_STATS.hard_kr, (unsigned long long)kr_bits,
               G_STATS.hard_kt, (unsigned long long)kt_bits,
               G_STATS.min_cell_kr, (unsigned long long)mkr_bits,
               G_STATS.min_slack_kr, (unsigned long long)skr_bits,
               G_STATS.min_slack_kt, (unsigned long long)skt_bits,
               nfail);
        return (nfail == 0) ? 0 : 1;
    }

    if (argc >= 5 && strcmp(argv[1], "--cell") == 0) {
        int sid = atoi(argv[2]), im = atoi(argv[3]), ih = atoi(argv[4]);
        if (sid < 1 || sid > 13) { fprintf(stderr, "invalid sid %d\n", sid); return 2; }
        const p5_strip_t *st = &P5_STRIPS[sid - 1];
        if (im < 0 || im >= st->nm || ih < 0 || ih >= st->nh) { fprintf(stderr, "invalid cell %d %d\n", im, ih); return 2; }
        double a = st->ma + ((st->mb - st->ma) * (double)im) / (double)st->nm;
        double b = (im == st->nm - 1) ? st->mb : (st->ma + ((st->mb - st->ma) * (double)(im + 1)) / (double)st->nm);
        double h0 = st->ha + ((st->hb - st->ha) * (double)ih) / (double)st->nh;
        double h1 = (ih == st->nh - 1) ? st->hb : (st->ha + ((st->hb - st->ha) * (double)(ih + 1)) / (double)st->nh);
        long cells = 0, slabs = 0;
        int ok = cert_box_v5_rec(a, b, h0, h1, 0.0, q2max, 0, &cells, &slabs);
        if (!ok) nfail++;
        double area = (b - a) * (h1 - h0);
        printf("CELL sid=%2d im=%2d ih=%2d [%.12f,%.12f]x[%.12f,%.12f] area=%.12f ok=%d cells=%ld slabs=%ld max_depth=%d max_kt=%.3f nfail=%ld\n",
               sid, im, ih, a, b, h0, h1, area, ok, cells, slabs, G_STATS.max_depth, G_STATS.max_kt, nfail);
        printf("  HARDEST sid=%2d [%.12f,%.12f]x[%.12f,%.12f] d=%d slabs=%ld kr=%.9f kt=%.9f\n",
               sid, G_STATS.hard_ma, G_STATS.hard_mb, G_STATS.hard_ha, G_STATS.hard_hb,
               G_STATS.hard_depth, G_STATS.hard_slabs, G_STATS.hard_kr, G_STATS.hard_kt);
        printf("  DEEPEST sid=%2d [%.12f,%.12f]x[%.12f,%.12f] d=%d slabs=%ld kr=%.9f kt=%.9f\n",
               sid, G_STATS.deep_ma, G_STATS.deep_mb, G_STATS.deep_ha, G_STATS.deep_hb,
               G_STATS.deep_depth, G_STATS.deep_slabs, G_STATS.deep_kr, G_STATS.deep_kt);
        return (nfail == 0) ? 0 : 1;
    }

    if (argc >= 5 && strcmp(argv[1], "--shard") == 0) {
        int sid = atoi(argv[2]), ih0 = atoi(argv[3]), ih1 = atoi(argv[4]);
        if (sid < 1 || sid > 13) { fprintf(stderr, "invalid sid %d\n", sid); return 2; }
        const p5_strip_t *st = &P5_STRIPS[sid - 1];
        if (ih0 < 0) ih0 = 0;
        if (ih1 > st->nh) ih1 = st->nh;
        long cells = 0, slabs = 0;
        int ok = run_strip_range(st, ih0, ih1, q2max, &cells, &slabs);
        double h0 = st->ha + ((st->hb - st->ha) * (double)ih0) / (double)st->nh;
        double h1 = (ih1 == st->nh) ? st->hb : (st->ha + ((st->hb - st->ha) * (double)ih1) / (double)st->nh);
        double area = (st->mb - st->ma) * (h1 - h0);
        printf("SHARD sid=%2d ih=[%2d,%2d) mu=[%.4f,%.4f] h=[%.6f,%.6f] area=%.9f ok=%d cells=%ld slabs=%ld max_depth=%d max_kt=%.3f nfail=%ld\n",
               sid, ih0, ih1, st->ma, st->mb, h0, h1, area, ok, cells, slabs, G_STATS.max_depth, G_STATS.max_kt, nfail);
        printf("  HARDEST sid=%2d [%.12f,%.12f]x[%.12f,%.12f] d=%d slabs=%ld kr=%.9f kt=%.9f\n",
               sid, G_STATS.hard_ma, G_STATS.hard_mb, G_STATS.hard_ha, G_STATS.hard_hb,
               G_STATS.hard_depth, G_STATS.hard_slabs, G_STATS.hard_kr, G_STATS.hard_kt);
        printf("  DEEPEST sid=%2d [%.12f,%.12f]x[%.12f,%.12f] d=%d slabs=%ld kr=%.9f kt=%.9f\n",
               sid, G_STATS.deep_ma, G_STATS.deep_mb, G_STATS.deep_ha, G_STATS.deep_hb,
               G_STATS.deep_depth, G_STATS.deep_slabs, G_STATS.deep_kr, G_STATS.deep_kt);
        return (nfail == 0) ? 0 : 1;
    }

    if (argc >= 3 && strcmp(argv[1], "--strip") == 0) {
        int sid = atoi(argv[2]);
        if (sid < 1 || sid > 13) { fprintf(stderr, "invalid sid %d\n", sid); return 2; }
        const p5_strip_t *st = &P5_STRIPS[sid - 1];
        long cells = 0, slabs = 0;
        int ok = run_strip_range(st, 0, st->nh, q2max, &cells, &slabs);
        double area = (st->mb - st->ma) * (st->hb - st->ha);
        printf("STRIP %2d mu=[%.4f,%.4f] h=[%.4f,%.4f] area=%.6f ok=%d cells=%ld slabs=%ld max_depth=%d max_kt=%.3f nfail=%ld\n",
               sid, st->ma, st->mb, st->ha, st->hb, area, ok, cells, slabs, G_STATS.max_depth, G_STATS.max_kt, nfail);
        return (nfail == 0) ? 0 : 1;
    }

    printf("STAGE 5 FINAL COMPACT-CORE CLOSURE CERTIFICATE (13 STRIPS, K_rem = 2.215200 -> 0.0)\n");
    long tot_cells = 0, tot_slabs = 0;
    double tot_area = 0.0;
    for (int i = 0; i < 13; i++) {
        const p5_strip_t *st = &P5_STRIPS[i];
        long cells = 0, slabs = 0;
        int ok = run_strip_range(st, 0, st->nh, q2max, &cells, &slabs);
        double area = (st->mb - st->ma) * (st->hb - st->ha);
        tot_cells += cells; tot_slabs += slabs;
        if (ok) tot_area += area;
        printf("  STRIP %2d mu=[%.4f,%.4f] h=[%.4f,%.4f] area=%.6f ok=%d cells=%7ld slabs=%10ld\n",
               st->sid, st->ma, st->mb, st->ha, st->hb, area, ok, cells, slabs);
        fflush(stdout);
    }
    printf("STAGE 5 TOTAL: closed_area=%.6f cells=%ld slabs=%ld max_depth=%d max_kt=%.3f\n",
           tot_area, tot_cells, tot_slabs, G_STATS.max_depth, G_STATS.max_kt);
    printf("OVERALL VERDICT: %s | NFAIL = %ld\n", (nfail == 0) ? "PASS" : "FAIL", nfail);
    return (nfail == 0) ? 0 : 1;
}
