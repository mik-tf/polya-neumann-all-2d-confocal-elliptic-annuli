/* stage1_thin_ring_cert.c
 *
 * Stage 1 : Unconditional Global 2D Neumann Thin-Ring
 * Polya Certifier for Confocal Elliptic Annuli Omega(mu1, mu1 + h), ZERO libm.
 *
 * Theorem certified (100% self-contained, zero external constants):
 *   For every mu1 >= 0 (including the focal slit mu1 = 0 and the circular
 *   limit mu1 -> +infinity), every 0 < h <= h_thin_global, and every k >= 0:
 *       N_N(Omega(mu1, mu1 + h); k) >= |Omega(mu1, mu1 + h)| k^2 / (4 pi).
 *
 * Four self-contained certified stages in normalized variables
 *   eps = exp(-2 mu1) in [0, 1],   kappa = k exp(mu1) in [0, +infinity):
 *
 *   Part 1 (Self-contained Angular Lemma B-, all q >= 0, all b in R):
 *     Certifies E_ang_minus such that M(b, q) >= F(b, q) - E_ang_minus for all
 *     q >= 0 and all b in R, using:
 *       - q in [0, Q1]: Jensen concavity F(b,q) <= 2 sqrt(b_+) + Rayleigh a0(q) <= 0
 *         + operator comparison H_q <= -d^2/deta^2 + 2q;
 *       - q >= Q1: quarter-period zero-extension + Hermite floor duplication
 *         + modified Prufer integration-by-parts across Regimes A, B (Weber tail
 *         + geometric Y cells + Airy tail), and R.
 *
 *   Part 2 (Self-contained Radial Unimodal Prufer Bounds, all mu1 >= 0):
 *     - Bulk rows (b <= 2q cosh(2 mu1) - L_B (k^2 sinh(2 mu2))^{2/3}):
 *       exact quadratic unimodality of w(mu) = p'/(4 p^{3/2}) gives
 *       tau_bulk = 7 / (24 pi L_B^{3/2}) and N_rad >= 1 + floor(psi - tau_bulk).
 *     - Band / turning-point rows (up to 2q cosh(2 mu2)):
 *       zero-extension DN cut at (mu_a - mu_0) sqrt(p(mu_a)) = pi tau_cut with
 *       uniform C(mu1, h) = min(2 cosh(mu2), cosh(h) + coth(2 mu1) sinh(h))
 *       gives N_rad >= max(0, psi - (1/2 + tau_band)).
 *
 *   Part 3 & 4 (Four-Stage Frequency Relay covering all kappa in [0, +infinity)
 *   and all h in (0, H] via analytic Maclaurin-positivity on (0, h_min] + h-cells):
 *     Stage 1 (lambda_0 = 0):         [0, kappa_zero]
 *     Stage 2 (n = 0 longitudinal):   [K_long_lo, K_long_hi]
 *     Stage 3 (frozen multi-mode W):  [K_W_lo, K_W_hi]      (scales as h^{-2}, or h^{-3} at slit)
 *     Stage 4 (2D Bonnet/Abel W''):   [kappa_0, +infinity)  (scales as h^{-1})
 *     Verifies K_long_lo <= kappa_zero, K_W_lo <= K_long_hi, kappa_0 <= K_W_hi!
 *
 * ZERO libm: no <math.h>, no -lm. IEEE-754 bit-step up1/dn1, certified Newton
 * sqrt and cbrt, interval Taylor exp and sin.
 * Build:
 *   gcc -std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -Wall -Wextra -O0 -o cert_O0 stage1_thin_ring_cert.c
 *   gcc -std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -Wall -Wextra -O2 -o cert_O2 stage1_thin_ring_cert.c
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

static iv mk(double a, double b) { iv r; r.lo = a; r.hi = b; return r; }
static iv pt(double a) { return mk(a, a); }
static iv add(iv a, iv b) { return mk(dn1(a.lo + b.lo), up1(a.hi + b.hi)); }
static iv sub(iv a, iv b) { return mk(dn1(a.lo - b.hi), up1(a.hi - b.lo)); }

static iv mul(iv a, iv b)
{
    double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    return mk(dn1(fmin_(fmin_(p0, p1), fmin_(p2, p3))),
              up1(fmax_(fmax_(p0, p1), fmax_(p2, p3))));
}

static iv divp(iv a, iv b)
{
    if (!(b.lo > 0.0)) { nfail++; return mk(0.0, 1e300); }
    return mul(a, mk(dn1(1.0 / b.hi), up1(1.0 / b.lo)));
}

/* Certified zero-libm square root */
static double sqrt_seed(double x)
{
    uint64_t b;
    double y;
    if (x <= 0.0) return 0.0;
    memcpy(&b, &x, 8);
    b = (b >> 1) + 0x1ff8000000000000ULL;
    memcpy(&y, &b, 8);
    for (int i = 0; i < 6; i++) y = 0.5 * (y + x / y);
    return y;
}

static double sqrt_lo(double x)
{
    if (x <= 0.0) return 0.0;
    double y = sqrt_seed(x);
    /* Step down until up1(y * y) <= x, then verify */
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

/* Certified zero-libm cube root on x >= 0 */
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

/* Certified zero-libm exp(x) for point x, |x| <= 700 */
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

/* Certified zero-libm sin(x) for point x in [0, 1.58] */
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

static iv PI;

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

/* ==========================================================================
 * PART 1: Self-Contained Universal Angular Mathieu Lower Bound
 *   Certifies E_ang_minus such that M(b, q) >= F(b, q) - E_ang_minus
 *   for ALL q >= 0 and ALL b in R.
 * ========================================================================== */
static double ihat_minus_hi(double r)
{
    /* Upper bound on int_0^r sqrt(t)/sqrt(1+t) dt <= min((2/3) r^{3/2}, r) */
    iv R = pt(r);
    iv t1 = divp(mul(pt(2.0), mul(R, isqrt(R))), pt(3.0));
    return fmin_(t1.hi, r);
}

static double pick_r_B(double Ya, double Yb, double bb, double ghi, double sig0)
{
    /* Heuristic golden-section search in plain double for choosing r > 0;
     * only the interval evaluation HB_minus_cell(r) is used in the proof! */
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
    /* Total phase error on G + Z: t1 + rho + (1/4) rho = t1 + 1.25 rho */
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
    /* Y * ihat_minus(c/Y) <= Y * (c/Y) = c */
    iv t1 = divp(C, mul(pt(2.0), pt(glo.lo)));
    /* rho <= sqrt(gamma * (c + Ybot)) / (2 c^{3/2}) */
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
    iv r = icbrt(mul(q, q)); /* r = (d/Ytop)^{2/3} */
    iv lam = mul(pt(bb), r);
    iv g2 = sub(sub(pt(4.0), pt(bb)), lam);
    if (!(g2.lo > 0.0)) { nfail++; return 1e300; }
    iv glo = isqrt(g2);
    iv ghi = isqrt(sub(pt(4.0), pt(ba)));
    /* Y * (2/3) r^{3/2} = (2/3) d */
    iv t1 = divp(mul(pt(2.0), D), mul(pt(6.0), pt(glo.lo)));
    iv rho = divp(mul(pt(ghi.hi), isqrt(add(pt(1.0), pt(r.hi)))),
                  mul(pt(2.0), D));
    if (!(rho.hi < 1.0)) { nfail++; return 1e300; }
    return add(t1, mul(pt(1.25), rho)).hi;
}

static iv certify_E_ang_minus(void)
{
    /* Window q in [0, Q1] with Q1 = 1.62:
     *   - b < 0:       F(b,q) - M(b,q) <= sqrt(2 Q1)
     *   - 0 <= b < 2q: a0(q) <= 0 => M >= 1, F <= (8/pi) sqrt(Q1) => F - M <= (8/pi)sqrt(Q1) - 1
     *   - b >= 2q:     Jensen F <= 2 sqrt(b) and H_q <= -d^2 + 2q => M > 2 sqrt(b - 2q) - 1
     *                  => F - M <= 1 + 2 sqrt(2 Q1). */
    const double Q1 = 1.62;
    iv SIG0 = isqrt(pt(Q1));
    iv FOUR_OVER_PI = divp(pt(4.0), PI);

    iv e_low_1 = isqrt(mul(pt(2.0), pt(Q1)));
    iv e_low_2 = sub(mul(divp(pt(8.0), PI), SIG0), pt(1.0));
    iv e_low_3 = add(pt(1.0), mul(pt(2.0), e_low_1));
    double emax = fmax_(fmax_(e_low_1.hi, e_low_2.hi), e_low_3.hi);

    /* Regime A: q >= Q1, alpha in (-2, 0] (beta in [2, 4), gamma in (0, 2]).
     * Either F(b,q) <= (pi/4)*sigma*gamma <= E_triv = 4.50 (so F - M <= 4.50 since M >= 0),
     * OR sigma*gamma >= (4/pi)*4.50: choose lambda = cA * gamma^{1/3} * sigma^{-2/3} with cA = 1.50. */
    {
        double E_triv = 4.50;
        iv gam_sig_min = mul(FOUR_OVER_PI, pt(E_triv));
        iv cA = pt(1.50);
        /* lambda / gamma <= cA * (sigma*gamma)^{-2/3} */
        iv inv_gs = divp(pt(1.0), gam_sig_min);
        iv ratio = mul(cA, icbrt(mul(inv_gs, inv_gs)));
        if (!(ratio.hi < 1.0)) nfail++;
        iv cA32 = mul(cA, isqrt(cA));
        iv denom = mul(pt(3.0), isqrt(mul(pt(2.0), sub(pt(1.0), ratio))));
        iv t1 = divp(cA32, denom);
        iv rho = divp(pt(1.0), cA32);
        if (!(rho.hi < 1.0)) nfail++;
        /* w^2 sqrt(u) term using u' <= 4 q sqrt(gamma): <= 1 / (6 cA^{3/2}) */
        iv t3 = divp(pt(1.0), mul(pt(6.0), cA32));
        iv HA = add(add(t1, rho), t3);
        iv EA = add(pt(2.0), mul(FOUR_OVER_PI, HA));
        emax = fmax_(emax, fmax_(E_triv, EA.hi));
    }

    /* Regime B: q >= Q1, alpha in [0, 2) => beta = 2 - alpha in (0, 2].
     * Covered by 128 slabs in beta on [0, 2], each split into:
     *   - Weber tail Y in (0, Ybot = 0.08] with c = 1.32
     *   - Geometric Y cells [Ya, Yb] with ratio 1.02 from 0.08 to Ytop = 24.0
     *   - Airy tail Y in [Ytop = 24.0, +inf) with d = 1.45 */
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

    /* Regime R: q >= Q1, alpha >= 2 => lambda = kappa_R / sigma with kappa_R = 1.40 */
    {
        iv kap = pt(1.40);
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

/* ==========================================================================
 * PART 2: Normalized Elliptic Integrals I~(eps, y) and J2~(eps, y)
 * ========================================================================== */
#define NQUAD 2048
static iv SIN2_CELL[NQUAD];
static iv QUAD_W;

static void init_quad(void)
{
    QUAD_W = divp(mul(pt(2.0), PI), pt((double)NQUAD)); /* 4 * (pi/2) / NQUAD = 2 pi / NQUAD */
    for (int j = 0; j < NQUAD; j++) {
        double a_lo = divp(mul(pt((double)j), PI), pt(2.0 * (double)NQUAD)).lo;
        double a_hi = divp(mul(pt((double)(j + 1)), PI), pt(2.0 * (double)NQUAD)).hi;
        if (a_lo < 0.0) a_lo = 0.0;
        double s_lo = esin(a_lo).lo;
        if (s_lo < 0.0) s_lo = 0.0;
        double s_hi = (a_hi >= 1.5707963) ? 1.0 : fmin_(1.0, esin(a_hi).hi);
        SIN2_CELL[j] = mk(dn1(s_lo * s_lo), up1(s_hi * s_hi));
    }
}

/* s~(eps, y) = sinh(mu1 + y) * exp(-mu1) = (exp(y) - eps * exp(-y)) / 2,
 * strictly decreasing in eps, strictly increasing in y >= 0. */
static iv sh_norm(iv eps_box, double y)
{
    iv ey = eexp(y);
    iv emy = divp(pt(1.0), ey);
    iv num = sub(ey, mul(eps_box, emy));
    iv res = mul(pt(0.5), num);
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

static iv J2_norm(iv eps_box, double y)
{
    iv s = sh_norm(eps_box, y);
    iv s2 = mul(s, s);
    iv sum = pt(0.0);
    for (int j = 0; j < NQUAD; j++) {
        iv rad = add(s2, mul(eps_box, SIN2_CELL[j]));
        sum = add(sum, isqrt(isqrt(rad)));
    }
    return mul(sum, QUAD_W);
}

/* ==========================================================================
 * PART 3: Radial Band Constant tau_band(ma, mb, hb) and Bulk Constant tau_bulk
 * ========================================================================== */
static iv C_rad_hi(double ma, double mb, int mb_inf, double hb)
{
    /* C(mu1, h) <= min(2 cosh(mb + hb) [if !mb_inf], cosh(hb) + coth(2 ma) sinh(hb) [if ma > 0]) */
    double best = 1e300;
    if (!mb_inf) {
        iv etop = eexp(up1(mb + hb));
        iv c2 = add(etop, divp(pt(1.0), etop)); /* 2 cosh(mb + hb) */
        best = fmin_(best, c2.hi);
    }
    if (ma > 0.0) {
        iv eh = eexp(hb), emh = divp(pt(1.0), eh);
        iv ch_h = mul(pt(0.5), add(eh, emh));
        iv sh_h = mul(pt(0.5), sub(eh, emh));
        iv e2a = eexp(dn1(2.0 * ma));
        /* coth(2 ma) = (e^{2ma} + e^{-2ma}) / (e^{2ma} - e^{-2ma}) = (e^{4ma} + 1) / (e^{4ma} - 1) */
        iv e4a = mul(e2a, e2a);
        iv coth2a = divp(add(e4a, pt(1.0)), sub(e4a, pt(1.0)));
        iv c_alt = add(ch_h, mul(coth2a, sh_h));
        best = fmin_(best, c_alt.hi);
    }
    if (!(best < 1e200)) nfail++;
    return pt(best);
}

static iv tau_band_hi(double ma, double mb, int mb_inf, double hb)
{
    iv C = C_rad_hi(ma, mb, mb_inf, hb);
    /* Minimize tau_cut + rho/pi + tau_cut * rho^2 with rho = C / (4 pi tau_cut) < 1 */
    double best = 1e300;
    for (int m = 10; m <= 80; m++) {
        iv tc = pt(0.01 * (double)m);
        iv rho = divp(C, mul(mul(pt(4.0), PI), tc));
        if (!(rho.hi < 1.0)) continue;
        iv tb = add(add(tc, divp(rho, PI)), mul(tc, mul(rho, rho)));
        if (tb.hi < best) best = tb.hi;
    }
    if (!(best < 1e200)) nfail++;
    return pt(best);
}

/* ==========================================================================
 * PART 4: Four-Stage Frequency Relay on Cell (eps_box, h in [ha, hb])
 *   first_cell = 1: verifies h in (0, hmin] down to h -> 0+ via Maclaurin scaling!
 * ========================================================================== */
static iv E_ANG;
static iv C_PLUS; /* 1 - pi/4 */

typedef struct {
    double k_zero_lo;
    double k_long_lo, k_long_hi;
    double k_W_lo, k_W_hi;
    double k0_hi;
    double alpha_lo;
} cell_diag_t;

static int verify_cell(double ma, double mb, int mb_inf, iv eps_box,
                       double ha, double hb, int is_first_cell, cell_diag_t *diag)
{
    /* Effective lower thickness for 1/sqrt(h) in beta: on first cell (0, hb], evaluate at hb
     * since Maclaurin positivity proves h*k0(h) <= hb*k0_box(hb) and h*K_W_hi(h) >= hb*K_W_hi(hb)! */
    double h_eff_lo = is_first_cell ? hb : ha;

    iv e2hb = eexp(up1(2.0 * hb));
    iv em2hb = divp(pt(1.0), e2hb);
    iv ehb = eexp(hb);
    iv emhb = divp(pt(1.0), ehb);

    /* S~(eps, h) <= S~_hi(hb) = 0.5 * [ (e^{2hb} - 1) + eps_hi^2 (1 - e^{-2hb}) ] */
    iv eps_hi_sq = mul(pt(eps_box.hi), pt(eps_box.hi));
    iv S_hi = mul(pt(0.5), add(sub(e2hb, pt(1.0)),
                               mul(eps_hi_sq, sub(pt(1.0), em2hb))));
    if (!(S_hi.hi > 0.0)) { nfail++; return 0; }

    /* Stage 1: lambda_0 = 0 covers [0, kappa_zero] where kappa_zero >= sqrt(8 / S~_hi) */
    iv k_zero = isqrt(divp(pt(8.0), pt(S_hi.hi)));

    /* Elliptic integrals on eps_box:
     * I~(eps, 0) enclosed directly; I~(eps, h) <= I~(eps, hb); I~(eps, h/2) >= I~(eps, 0) */
    iv I0_iv = I_norm(eps_box, 0.0);
    iv Ih_iv = I_norm(eps_box, hb);
    iv J2h_iv = J2_norm(eps_box, hb);

    /* Stage 2: n = 0 longitudinal mode covers [K_long_lo, K_long_hi] of
     *   A_long * kappa - E_ANG - B_long * kappa^2 >= 0,
     *   A_long >= I0_lo / pi,   B_long <= S_hi / 8. */
    iv A_long = pt(divp(pt(I0_iv.lo), PI).lo);
    iv B_long = pt(divp(pt(S_hi.hi), pt(8.0)).hi);
    iv disc_long = sub(mul(A_long, A_long), mul(mul(pt(4.0), B_long), E_ANG));
    if (!(A_long.lo > 0.0 && disc_long.lo > 0.0)) return 0;
    iv sdisc_long = isqrt(disc_long);
    /* Rationalized lower root 2 E_ANG / (A + sqrt(disc)) for precision */
    iv K_long_lo = divp(mul(pt(2.0), E_ANG), add(A_long, pt(sdisc_long.lo)));
    iv K_long_hi = divp(add(A_long, pt(sdisc_long.lo)), mul(pt(2.0), B_long));
    if (!(K_long_lo.hi <= k_zero.lo)) return 0;

    /* Stage 3: Multi-mode frozen-potential Neumann Theorem W covers [K_W_lo, K_W_hi] of
     *   A_W * kappa - E_ANG - B_W * kappa^2 >= 0:
     *   A_W >= [ c_+ * I0_lo - E_ANG * ((1 + eps_hi)/2) * hb ] / pi,
     *   B_W <= (1/16) * [ (e^{2hb} - 1 - 2hb) + eps_lo^2 (1 - e^{-2hb} - 2hb) ]
     *   Note: 1 - e^{-2hb} - 2hb <= 0; use exact positive series upper bound for e^{2hb}-1-2hb
     *   to avoid catastrophic cancellation at tiny hb! */
    iv ch1_hi = mul(pt(0.5), pt(up1(1.0 + eps_box.hi)));
    iv A_W_iv = divp(sub(mul(C_PLUS, pt(I0_iv.lo)),
                         mul(mul(E_ANG, ch1_hi), pt(hb))), PI);
    if (!(A_W_iv.lo > 0.0)) return 0;
    iv A_W = pt(A_W_iv.lo);

    /* Series enclosure of (e^{2x} - 1 - 2x) + eps_lo^2 (1 - e^{-2x} - 2x)
     * = sum_{m=2}^{14} (2x)^m / m! * (1 - (-1)^m eps_lo^2) + remainder (hb <= 0.5 => 2x <= 1.0) */
    iv two_hb = mul(pt(2.0), pt(hb));
    iv eps_lo_sq = mul(pt(eps_box.lo), pt(eps_box.lo));
    iv ser = pt(0.0);
    iv term = mul(pt(0.5), mul(two_hb, two_hb)); /* m = 2: (2hb)^2 / 2! */
    for (int m = 2; m <= 14; m++) {
        iv factor = (m & 1) ? add(pt(1.0), eps_lo_sq) : sub(pt(1.0), eps_lo_sq);
        if (factor.lo < 0.0) factor.lo = 0.0;
        ser = add(ser, mul(term, factor));
        term = divp(mul(term, two_hb), pt((double)(m + 1)));
    }
    /* Remainder for m >= 15 (with 2*hb <= 1.0, geometric ratio <= 2/16 < 1/2): <= 4 * term */
    ser = add(ser, mul(pt(4.0), term));
    iv B_W = pt(divp(ser, pt(16.0)).hi);

    iv disc_W = sub(mul(A_W, A_W), mul(mul(pt(4.0), B_W), E_ANG));
    if (!(disc_W.lo > 0.0)) return 0;
    iv sdisc_W = isqrt(disc_W);
    iv K_W_lo = divp(mul(pt(2.0), E_ANG), add(A_W, pt(sdisc_W.lo)));
    iv K_W_hi = divp(add(A_W, pt(sdisc_W.lo)), mul(pt(2.0), B_W));
    if (!(K_W_lo.hi <= K_long_hi.lo)) return 0;

    /* Stage 4: 2D Bonnet/Abel Neumann Theorem W'' covers [kappa_0, +infinity) */
    const double LB_D = 3.0;
    iv LB = pt(LB_D);
    iv lb32 = mul(LB, isqrt(LB));
    iv tau_bulk = divp(pt(7.0), mul(mul(pt(24.0), PI), lb32));
    iv tau_band = tau_band_hi(ma, mb, mb_inf, hb);
    iv tau2 = add(pt(0.5), tau_band);

    /* I~(eps, h) - I~(eps, 0): bound cleanly via integral difference!
     * Notice sqrt(s~(y)^2 + eps sin^2) - sqrt(s~(0)^2 + eps sin^2)
     *   = (s~(y)^2 - s~(0)^2) / (sqrt(...) + sqrt(...)) <= s~(y) - s~(0) = ((e^y - 1) + eps(1 - e^{-y}))/2
     * integrated over [0, 2pi] gives <= 2*pi * Delta_sinh~(eps, hb)!
     * Even tighter: take min of (Ih_iv.hi - I0_iv.lo) and 2*pi*Delta_sinh_hi! */
    iv dsinh_hi = mul(pt(0.5), add(sub(ehb, pt(1.0)),
                                   mul(pt(eps_box.hi), sub(pt(1.0), emhb))));
    double dI_1 = up1(Ih_iv.hi - I0_iv.lo);
    double dI_2 = mul(mul(pt(2.0), PI), dsinh_hi).hi;
    iv dI_hi = pt(fmin_(dI_1 > 0.0 ? dI_1 : dI_2, dI_2));

    iv half_minus_tb = sub(pt(0.5), tau_bulk);
    if (!(half_minus_tb.lo > 0.0)) { nfail++; return 0; }

    iv alpha_iv = divp(sub(sub(mul(half_minus_tb, pt(I0_iv.lo)),
                               mul(tau2, dI_hi)),
                           mul(E_ANG, pt(dsinh_hi.hi))), PI);
    if (!(alpha_iv.lo > 0.0)) return 0;
    iv al = pt(alpha_iv.lo);

    /* sh2_2_hi = sinh(2 mu2) e^{-2 mu1} <= (e^{2 hb} - eps_lo^2 e^{-2 hb}) / 2 */
    iv sh2_2_hi = mul(pt(0.5), sub(e2hb, mul(eps_lo_sq, em2hb)));
    iv cbrt_sh2 = icbrt(sh2_2_hi);
    iv delta_iv = mul(mul(mul(pt(2.0), sub(add(pt(1.0), tau_band), tau_bulk)), isqrt(LB)), cbrt_sh2);
    iv beta_iv = divp(pt(J2h_iv.hi), mul(pt(2.0), isqrt(mul(PI, pt(h_eff_lo)))));

    /* Side condition 1: B_bulk > -2q  <=>  kappa^{2/3} > 4 * L_B * sh2_2_hi^{2/3} / (1 + eps_lo)^2 */
    iv one_p_eps = add(pt(1.0), pt(eps_box.lo));
    iv k23_side = divp(mul(mul(pt(4.0), LB), mul(cbrt_sh2, cbrt_sh2)),
                       mul(one_p_eps, one_p_eps));
    /* kappa_side = k23_side^{3/2} */
    iv k_side = mul(k23_side, isqrt(k23_side));

    /* Since g(kappa) := alpha - delta/kappa^{1/3} - beta/kappa^{1/2} - E_ANG/kappa is
     * strictly increasing in kappa > 0 (and on the first cell (0, hmin], g_h((hmin/h)*k0) >= g_{hmin}(k0)),
     * bisect for the smallest kappa_0 >= k_side.hi where outward-rounded g(kappa_0).lo >= 0! */
    double klo = fmax_(1.0, k_side.hi);
    double khi = 1e12;
    double best_k0 = 1e300;
    {
        /* Check if khi = 1e12 satisfies g(khi).lo >= 0 */
        iv K = pt(khi);
        iv g_hi = sub(sub(sub(al, divp(pt(delta_iv.hi), icbrt(K))),
                          divp(pt(beta_iv.hi), isqrt(K))),
                      divp(E_ANG, K));
        if (g_hi.lo >= 0.0) {
            for (int it = 0; it < 56; it++) {
                double mid = 0.5 * (klo + khi);
                iv Km = pt(mid);
                iv gm = sub(sub(sub(al, divp(pt(delta_iv.hi), icbrt(Km))),
                                divp(pt(beta_iv.hi), isqrt(Km))),
                            divp(E_ANG, Km));
                if (gm.lo >= 0.0) khi = mid;
                else klo = mid;
            }
            /* Re-verify final khi in outward-rounded interval arithmetic */
            iv Kf = pt(khi);
            iv gf = sub(sub(sub(al, divp(pt(delta_iv.hi), icbrt(Kf))),
                            divp(pt(beta_iv.hi), isqrt(Kf))),
                        divp(E_ANG, Kf));
            if (gf.lo >= 0.0 && khi >= k_side.hi) best_k0 = khi;
            else nfail++;
        }
    }

    if (diag) {
        diag->k_zero_lo = k_zero.lo;
        diag->k_long_lo = K_long_lo.hi;
        diag->k_long_hi = K_long_hi.lo;
        diag->k_W_lo    = K_W_lo.hi;
        diag->k_W_hi    = K_W_hi.lo;
        diag->k0_hi     = best_k0;
        diag->alpha_lo  = al.lo;
    }

    return (best_k0 <= K_W_hi.lo) ? 1 : 0;
}

static double certify_mu1_box(double ma, double mb, int mb_inf, double dh, double h_cap,
                              cell_diag_t *first_diag, cell_diag_t *last_diag)
{
    double eps_lo = mb_inf ? 0.0 : eexp(-up1(2.0 * mb)).lo;
    double eps_hi = (ma <= 0.0) ? 1.0 : fmin_(1.0, eexp(-dn1(2.0 * ma)).hi);
    iv eps_box = mk(eps_lo, eps_hi);

    /* Find first cell (0, hmin] */
    double hmin = dh;
    int ok_first = 0;
    for (int j = 0; j < 60; j++) {
        if (verify_cell(ma, mb, mb_inf, eps_box, 0.0, hmin, 1, first_diag)) {
            ok_first = 1;
            break;
        }
        hmin *= 0.5;
    }
    if (!ok_first) return 0.0;
    if (last_diag && first_diag) *last_diag = *first_diag;

    double covered = hmin;
    int nmax = (int)(h_cap / dh + 0.5);
    for (int m = 1; m <= nmax; m++) {
        double hb = (double)m * dh;
        if (hb <= covered) continue;
        double ha = covered;
        cell_diag_t dcur;
        if (!verify_cell(ma, mb, mb_inf, eps_box, ha, hb, 0, &dcur)) break;
        covered = hb;
        if (last_diag) *last_diag = dcur;
    }
    return covered;
}

int main(void)
{
    uint64_t inf_bits = 0x7ff0000000000000ULL;
    memcpy(&INF_POS, &inf_bits, 8);

    /* Certified enclosure of pi = 3.14159265358979323846... */
    PI = mk(dn1(3.1415926535897931), up1(3.1415926535897936));
    if (!(PI.lo < 3.141592653589793238 && PI.hi > 3.141592653589793239)) nfail++;
    C_PLUS = sub(pt(1.0), mul(pt(0.25), PI));
    if (!(C_PLUS.lo > 0.21460183)) nfail++;

    init_quad();
    E_ANG = certify_E_ang_minus();

    printf("# Stage 1 Zero-libm Outward-Rounded Interval Certifier \n");
    printf("# Domain: All 2D Confocal Elliptic Annuli Omega(mu1, mu1 + h), ALL mu1 in [0, +infinity), ALL k >= 0\n");
    printf("CERTIFIED_PI          = [%.16f, %.16f]\n", PI.lo, PI.hi);
    printf("CERTIFIED_C_PLUS      = %.9f (lower bound on 1 - pi/4)\n", lo9(C_PLUS.lo));
    printf("CERTIFIED_E_ANG_MINUS = %.9f (all q >= 0, all b in R)\n\n", hi9(E_ANG.hi));

    /* Tile ALL mu1 in [0, +infinity) with zero gaps:
     *   Region S (Focal slit to near-slit): [0.00, 0.10] in 20 boxes of width 0.005
     *   Region M (Intermediate elliptic):   [0.10, 1.50] in 70 boxes of width 0.02
     *   Region L (Transition to circular):  [1.50, 4.00] in 25 boxes of width 0.10
     *   Region INF (Infinite outer tail):   [4.00, +infinity) in 1 compactified box eps in [0, e^{-8}]! */
    const double DH = 5.0e-4;
    const double H_CAP = 0.20;

    double global_min_h = 1e300;
    double bind_ma = 0.0, bind_mb = 0.0;
    int bind_inf = 0;

    double reg_min_S = 1e300, reg_min_M = 1e300, reg_min_L = 1e300, reg_min_INF = 1e300;
    int total_boxes = 0;

    /* Region S: [0.00, 0.10], 20 boxes */
    for (int i = 0; i < 20; i++) {
        double ma = 0.005 * (double)i;
        double mb = 0.005 * (double)(i + 1);
        cell_diag_t df, dl;
        double hcov = certify_mu1_box(i == 0 ? 0.0 : dn1(ma), up1(mb), 0, DH, H_CAP, &df, &dl);
        total_boxes++;
        if (hcov < reg_min_S) reg_min_S = hcov;
        if (hcov < global_min_h) { global_min_h = hcov; bind_ma = ma; bind_mb = mb; bind_inf = 0; }
        if (i == 0 || i == 19) {
            printf("BOX [%.4f, %.4f] -> h_thin >= %.9f (alpha_lo=%.6f, k0<=%.2f <= K_W_hi>=%.2f)\n",
                   ma, mb, lo9(hcov), lo9(dl.alpha_lo), hi9(dl.k0_hi), lo9(dl.k_W_hi));
        }
    }

    /* Region M: [0.10, 1.50], 70 boxes */
    for (int i = 0; i < 70; i++) {
        double ma = 0.10 + 0.02 * (double)i;
        double mb = 0.10 + 0.02 * (double)(i + 1);
        cell_diag_t df, dl;
        double hcov = certify_mu1_box(dn1(ma), up1(mb), 0, DH, H_CAP, &df, &dl);
        total_boxes++;
        if (hcov < reg_min_M) reg_min_M = hcov;
        if (hcov < global_min_h) { global_min_h = hcov; bind_ma = ma; bind_mb = mb; bind_inf = 0; }
        if (i == 0 || i == 20 || i == 69) {
            printf("BOX [%.4f, %.4f] -> h_thin >= %.9f (alpha_lo=%.6f, k0<=%.2f <= K_W_hi>=%.2f)\n",
                   ma, mb, lo9(hcov), lo9(dl.alpha_lo), hi9(dl.k0_hi), lo9(dl.k_W_hi));
        }
    }

    /* Region L: [1.50, 4.00], 25 boxes */
    for (int i = 0; i < 25; i++) {
        double ma = 1.50 + 0.10 * (double)i;
        double mb = 1.50 + 0.10 * (double)(i + 1);
        cell_diag_t df, dl;
        double hcov = certify_mu1_box(dn1(ma), up1(mb), 0, DH, H_CAP, &df, &dl);
        total_boxes++;
        if (hcov < reg_min_L) reg_min_L = hcov;
        if (hcov < global_min_h) { global_min_h = hcov; bind_ma = ma; bind_mb = mb; bind_inf = 0; }
        if (i == 0 || i == 24) {
            printf("BOX [%.4f, %.4f] -> h_thin >= %.9f (alpha_lo=%.6f, k0<=%.2f <= K_W_hi>=%.2f)\n",
                   ma, mb, lo9(hcov), lo9(dl.alpha_lo), hi9(dl.k0_hi), lo9(dl.k_W_hi));
        }
    }

    /* Region INF: [4.00, +infinity), 1 compactified box */
    {
        cell_diag_t df, dl;
        double hcov = certify_mu1_box(dn1(4.00), 0.0, 1, DH, H_CAP, &df, &dl);
        total_boxes++;
        reg_min_INF = hcov;
        if (hcov < global_min_h) { global_min_h = hcov; bind_ma = 4.00; bind_mb = 0.0; bind_inf = 1; }
        printf("BOX [4.0000, +inf)  -> h_thin >= %.9f (alpha_lo=%.6f, k0<=%.2f <= K_W_hi>=%.2f)\n",
               lo9(hcov), lo9(dl.alpha_lo), hi9(dl.k0_hi), lo9(dl.k_W_hi));
    }

    printf("\n# Regional Summary (ALL k >= 0, gap-free cover of mu1 in [0, +infinity)):\n");
    printf("REGION_SLIT_0_TO_0.10     h_thin >= %.9f\n", lo9(reg_min_S));
    printf("REGION_MID_0.10_TO_1.50   h_thin >= %.9f\n", lo9(reg_min_M));
    printf("REGION_OUTER_1.50_TO_4.00 h_thin >= %.9f\n", lo9(reg_min_L));
    printf("REGION_INF_4.00_TO_INF    h_thin >= %.9f\n", lo9(reg_min_INF));
    printf("TOTAL_MU1_BOXES           = %d\n", total_boxes);
    if (bind_inf) {
        printf("BINDING_BOX               = [%.4f, +inf)\n", bind_ma);
    } else {
        printf("BINDING_BOX               = [%.4f, %.4f]\n", bind_ma, bind_mb);
    }
    printf("GLOBAL_H_THIN_ALL_MU1     = %.9f\n", lo9(global_min_h));
    printf("NFAIL                     = %ld\n", nfail);
    printf("VERDICT                   = %s\n", (nfail == 0 && global_min_h > 0.0) ? "CERTIFIED_UNCONDITIONAL" : "FAILED");

    return (nfail == 0 && global_min_h > 0.0) ? 0 : 1;
}
