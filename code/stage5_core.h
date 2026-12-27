#ifndef STAGE5_CORE_H
#define STAGE5_CORE_H

#include <stdint.h>
#include <string.h>

#ifdef __CUDACC__
#define HD __host__ __device__
#define HD_NI __host__ __device__ __noinline__
#else
#define HD
#define HD_NI
#endif

typedef struct { double lo, hi; } iv;

#define NQ_FAST 128
#define NSEC_F 16
#define MY_OUT 64
#define NTIERS 8
#define NCOARSE 512

typedef struct {
    double INF_POS;
    iv PI;
    iv SQRT2;
    iv E_ANG;
    iv COS2_FAST[NQ_FAST];
    iv QW_FAST;
    iv SEC_U_A[NSEC_F];
    iv SEC_U_B[NSEC_F];
    iv SEC_LAM_HI[NSEC_F];
    iv SEC_WEIGHT_LO;
} p5_consts_t;

typedef struct {
    double dy_lo;
    iv eps2_sq;
    iv U_end[MY_OUT + 1];
    iv U_mid[MY_OUT];
    double M1_hi[MY_OUT + 1];
} p5_psi_prof_t;

typedef struct {
    double ma, mb, ha, hb;
    double ko_start;
    double ko_target;
} p5_box_task_t;

typedef struct {
    int ok;
    int err;
    int slabs;
    int _pad;
    double ko_reached;
} p5_box_res_t;

static HD double p5_up1(double x, double inf_pos)
{
    if (x != x || x == inf_pos) return x;
    if (x == 0.0) {
#ifdef __CUDA_ARCH__
        return __longlong_as_double(1LL);
#else
        uint64_t b = 1ULL;
        memcpy(&x, &b, 8);
        return x;
#endif
    }
#ifdef __CUDA_ARCH__
    unsigned long long b = (unsigned long long)__double_as_longlong(x);
    if (x > 0.0) b++; else b--;
    return __longlong_as_double((long long)b);
#else
    uint64_t b;
    memcpy(&b, &x, 8);
    if (x > 0.0) b++; else b--;
    memcpy(&x, &b, 8);
    return x;
#endif
}

static HD double p5_dn1(double x, double inf_pos) { return -p5_up1(-x, inf_pos); }
static HD double p5_fmin(double a, double b) { return a < b ? a : b; }
static HD double p5_fmax(double a, double b) { return a > b ? a : b; }
static HD double p5_fabs(double a) { return a < 0.0 ? -a : a; }

static HD iv p5_mk(double a, double b) { iv r; r.lo = a; r.hi = b; return r; }
static HD iv p5_pt(double a) { iv r; r.lo = a; r.hi = a; return r; }

static HD iv p5_add(iv a, iv b, double inf_pos)
{
    iv r;
    r.lo = -p5_up1(-(a.lo + b.lo), inf_pos);
    r.hi = p5_up1(a.hi + b.hi, inf_pos);
    return r;
}

static HD iv p5_sub(iv a, iv b, double inf_pos)
{
    iv r;
    r.lo = -p5_up1(-(a.lo - b.hi), inf_pos);
    r.hi = p5_up1(a.hi - b.lo, inf_pos);
    return r;
}

static HD iv p5_mul(iv a, iv b, double inf_pos)
{
    double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    double mn0 = (p0 < p1) ? p0 : p1, mn1 = (p2 < p3) ? p2 : p3;
    double mx0 = (p0 > p1) ? p0 : p1, mx1 = (p2 > p3) ? p2 : p3;
    iv r;
    r.lo = -p5_up1(-((mn0 < mn1) ? mn0 : mn1), inf_pos);
    r.hi = p5_up1((mx0 > mx1) ? mx0 : mx1, inf_pos);
    return r;
}

static HD iv p5_divp(iv a, iv b, double inf_pos, int *err)
{
    iv r, inv_b;
    if (!(b.lo > 0.0)) { *err |= 1; r.lo = 0.0; r.hi = 1e300; return r; }
    inv_b.lo = -p5_up1(-(1.0 / b.hi), inf_pos);
    inv_b.hi = p5_up1(1.0 / b.lo, inf_pos);
    return p5_mul(a, inv_b, inf_pos);
}

static HD double p5_sqrt_seed(double x)
{
    double y;
    if (x <= 0.0) return 0.0;
#ifdef __CUDA_ARCH__
    unsigned long long b = (unsigned long long)__double_as_longlong(x);
    b = (b >> 1) + 0x1ff8000000000000ULL;
    y = __longlong_as_double((long long)b);
#else
    uint64_t b;
    memcpy(&b, &x, 8);
    b = (b >> 1) + 0x1ff8000000000000ULL;
    memcpy(&y, &b, 8);
#endif
    for (int i = 0; i < 6; i++) y = 0.5 * (y + x / y);
    return y;
}

static HD double p5_sqrt_lo(double x, double inf_pos, int *err)
{
    if (x <= 0.0) return 0.0;
    double y = p5_sqrt_seed(x);
    for (int k = 0; k < 16 && p5_up1(y * y, inf_pos) > x; k++) y = p5_dn1(y, inf_pos);
    for (int k = 0; k < 16 && p5_up1(p5_up1(y, inf_pos) * p5_up1(y, inf_pos), inf_pos) <= x; k++) y = p5_up1(y, inf_pos);
    if (!(p5_up1(y * y, inf_pos) <= x)) { *err |= 1; return 0.0; }
    return y;
}

static HD double p5_sqrt_hi(double x, double inf_pos, int *err)
{
    if (x <= 0.0) return 0.0;
    double y = p5_sqrt_seed(x);
    for (int k = 0; k < 16 && p5_dn1(y * y, inf_pos) < x; k++) y = p5_up1(y, inf_pos);
    for (int k = 0; k < 16 && p5_dn1(p5_dn1(y, inf_pos) * p5_dn1(y, inf_pos), inf_pos) >= x; k++) y = p5_dn1(y, inf_pos);
    if (!(p5_dn1(y * y, inf_pos) >= x)) { *err |= 1; return 1e300; }
    return y;
}

static HD iv p5_isqrt(iv a, double inf_pos, int *err)
{
    return p5_mk(a.lo <= 0.0 ? 0.0 : p5_sqrt_lo(a.lo, inf_pos, err),
                 a.hi <= 0.0 ? 0.0 : p5_sqrt_hi(a.hi, inf_pos, err));
}

static HD double p5_cbrt_seed(double x)
{
    double y;
    if (x <= 0.0) return 0.0;
#ifdef __CUDA_ARCH__
    unsigned long long b = (unsigned long long)__double_as_longlong(x);
    b = b / 3ULL + 0x2a9f789390000000ULL;
    y = __longlong_as_double((long long)b);
#else
    uint64_t b;
    memcpy(&b, &x, 8);
    b = b / 3ULL + 0x2a9f789390000000ULL;
    memcpy(&y, &b, 8);
#endif
    for (int i = 0; i < 8; i++) y = (2.0 * y + x / (y * y)) / 3.0;
    return y;
}

static HD double p5_cbrt_lo(double x, double inf_pos, int *err)
{
    if (x <= 0.0) return 0.0;
    double y = p5_cbrt_seed(x);
    for (int k = 0; k < 24 && p5_up1(p5_up1(y * y, inf_pos) * y, inf_pos) > x; k++) y = p5_dn1(y, inf_pos);
    if (!(p5_up1(p5_up1(y * y, inf_pos) * y, inf_pos) <= x)) { *err |= 1; return 0.0; }
    return y;
}

static HD double p5_cbrt_hi(double x, double inf_pos, int *err)
{
    if (x <= 0.0) return 0.0;
    double y = p5_cbrt_seed(x);
    for (int k = 0; k < 24 && p5_dn1(p5_dn1(y * y, inf_pos) * y, inf_pos) < x; k++) y = p5_up1(y, inf_pos);
    if (!(p5_dn1(p5_dn1(y * y, inf_pos) * y, inf_pos) >= x)) { *err |= 1; return 1e300; }
    return y;
}

static HD iv p5_icbrt(iv a, double inf_pos, int *err)
{
    return p5_mk(a.lo <= 0.0 ? 0.0 : p5_cbrt_lo(a.lo, inf_pos, err),
                 a.hi <= 0.0 ? 0.0 : p5_cbrt_hi(a.hi, inf_pos, err));
}

static HD_NI iv p5_eexp(double x, double inf_pos, int *err)
{
    int k = 0, neg = 0;
    double y = x;
    iv s, t, R;
    if (x == 0.0) return p5_pt(1.0);
    if (x < 0.0) { neg = 1; y = -x; }
    while (y > 0.0625) { y *= 0.5; k++; }
    s = p5_pt(1.0);
    t = p5_pt(1.0);
    for (int n = 1; n <= 14; n++) {
        t = p5_divp(p5_mul(t, p5_pt(y), inf_pos), p5_pt((double)n), inf_pos, err);
        s = p5_add(s, t, inf_pos);
    }
    R = p5_divp(p5_mul(t, p5_pt(y), inf_pos), p5_pt(15.0), inf_pos, err);
    s = p5_add(s, p5_mk(0.0, p5_mul(p5_pt(2.0), R, inf_pos).hi), inf_pos);
    while (k-- > 0) s = p5_mul(s, s, inf_pos);
    if (neg) s = p5_divp(p5_pt(1.0), s, inf_pos, err);
    return s;
}

static HD iv p5_eexp_iv(iv x, double inf_pos, int *err)
{
    return p5_mk(p5_eexp(x.lo, inf_pos, err).lo, p5_eexp(x.hi, inf_pos, err).hi);
}

static HD iv p5_esin(double x, double inf_pos, int *err)
{
    if (x <= 0.0) return p5_pt(0.0);
    iv s = p5_pt(x), t = p5_pt(x), x2 = p5_mul(p5_pt(x), p5_pt(x), inf_pos);
    for (int k = 1; k <= 12; k++) {
        t = p5_divp(p5_mul(t, x2, inf_pos), p5_pt((double)(2 * k) * (double)(2 * k + 1)), inf_pos, err);
        s = (k & 1) ? p5_sub(s, t, inf_pos) : p5_add(s, t, inf_pos);
    }
    t = p5_divp(p5_mul(t, x2, inf_pos), p5_pt(26.0 * 27.0), inf_pos, err);
    return p5_add(s, p5_mk(-t.hi, t.hi), inf_pos);
}

static HD_NI iv p5_esin_pos_iv(iv th, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    double m = 0.5 * (th.lo + th.hi);
    double rad = p5_up1(p5_fmax(th.hi - m, m - th.lo), ip);
    long long q = (long long)(m / (2.0 * C->PI.hi));
    if (q < 0) q = 0;
    iv rem = p5_sub(p5_pt(m), p5_mul(p5_pt((double)q), p5_mul(p5_pt(2.0), C->PI, ip), ip), ip);
    while (rem.hi > 2.0 * C->PI.lo) {
        q++;
        rem = p5_sub(p5_pt(m), p5_mul(p5_pt((double)q), p5_mul(p5_pt(2.0), C->PI, ip), ip), ip);
    }
    if (rem.lo < 0.0) rem.lo = 0.0;
    double rm = 0.5 * (rem.lo + rem.hi);
    double rrad = p5_up1(rad + p5_up1(p5_fmax(rem.hi - rm, rm - rem.lo), ip), ip);
    iv val;
    if (rm <= 0.5 * C->PI.lo) {
        val = p5_esin(rm, ip, err);
    } else if (rm <= C->PI.lo) {
        iv arg = p5_sub(C->PI, p5_pt(rm), ip);
        double am = 0.5 * (arg.lo + arg.hi);
        double ar = p5_up1(p5_fmax(arg.hi - am, am - arg.lo), ip);
        val = p5_esin(am < 0.0 ? 0.0 : am, ip, err);
        rrad = p5_up1(rrad + ar, ip);
    } else if (rm <= 1.5 * C->PI.lo) {
        iv arg = p5_sub(p5_pt(rm), C->PI, ip);
        double am = 0.5 * (arg.lo + arg.hi);
        double ar = p5_up1(p5_fmax(arg.hi - am, am - arg.lo), ip);
        iv sv = p5_esin(am < 0.0 ? 0.0 : am, ip, err);
        val = p5_mk(-sv.hi, -sv.lo);
        rrad = p5_up1(rrad + ar, ip);
    } else {
        iv arg = p5_sub(p5_mul(p5_pt(2.0), C->PI, ip), p5_pt(rm), ip);
        double am = 0.5 * (arg.lo + arg.hi);
        double ar = p5_up1(p5_fmax(arg.hi - am, am - arg.lo), ip);
        iv sv = p5_esin(am < 0.0 ? 0.0 : am, ip, err);
        val = p5_mk(-sv.hi, -sv.lo);
        rrad = p5_up1(rrad + ar, ip);
    }
    return p5_add(val, p5_mk(-rrad, rrad), ip);
}

static HD iv p5_ecos_pos_iv(iv th, const p5_consts_t *C, int *err)
{
    return p5_esin_pos_iv(p5_add(th, p5_mul(p5_pt(0.5), C->PI, C->INF_POS), C->INF_POS), C, err);
}

static HD double p5_asin_small_lo(double y, double ip, int *err)
{
    if (y <= 0.0) return 0.0;
    iv Y = p5_pt(y), Y2 = p5_mul(Y, Y, ip);
    iv sum = Y, term = Y;
    for (int k = 1; k <= 14; k++) {
        iv num = p5_mul(p5_pt((double)(2 * k - 1) * (double)(2 * k - 1)), Y2, ip);
        iv den = p5_pt((double)(2 * k) * (double)(2 * k + 1));
        term = p5_divp(p5_mul(term, num, ip), den, ip, err);
        sum = p5_add(sum, term, ip);
    }
    return sum.lo;
}

static HD double p5_asin_small_hi(double y, double ip, int *err)
{
    if (y <= 0.0) return 0.0;
    iv Y = p5_pt(y), Y2 = p5_mul(Y, Y, ip);
    iv sum = Y, term = Y;
    for (int k = 1; k <= 14; k++) {
        iv num = p5_mul(p5_pt((double)(2 * k - 1) * (double)(2 * k - 1)), Y2, ip);
        iv den = p5_pt((double)(2 * k) * (double)(2 * k + 1));
        term = p5_divp(p5_mul(term, num, ip), den, ip, err);
        sum = p5_add(sum, term, ip);
    }
    iv denom = p5_sub(p5_pt(1.0), Y2, ip);
    if (!(denom.lo > 0.0)) return 1e300;
    iv rem = p5_divp(p5_mul(term, Y2, ip), denom, ip, err);
    return p5_add(sum, rem, ip).hi;
}

static HD_NI iv p5_iacos01(iv X, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    double xlo = (X.lo < 0.0) ? 0.0 : ((X.lo > 1.0) ? 1.0 : X.lo);
    double xhi = (X.hi < 0.0) ? 0.0 : ((X.hi > 1.0) ? 1.0 : X.hi);
    double pi2_lo = p5_mul(p5_pt(0.5), C->PI, ip).lo;
    double pi2_hi = p5_mul(p5_pt(0.5), C->PI, ip).hi;
    double th_hi, th_lo;
    if (xlo <= 0.70710678) {
        th_hi = p5_sub(p5_pt(pi2_hi), p5_pt(p5_asin_small_lo(xlo, ip, err)), ip).hi;
    } else {
        double d = p5_up1(1.0 - p5_dn1(xlo * xlo, ip), ip);
        th_hi = (d > 0.0) ? p5_asin_small_hi(p5_sqrt_hi(d, ip, err), ip, err) : 0.0;
    }
    if (xhi <= 0.70710678) {
        th_lo = p5_sub(p5_pt(pi2_lo), p5_pt(p5_asin_small_hi(xhi, ip, err)), ip).lo;
        if (th_lo < 0.0) th_lo = 0.0;
    } else {
        double d = p5_dn1(1.0 - p5_up1(xhi * xhi, ip), ip);
        th_lo = (d > 0.0) ? p5_asin_small_lo(p5_sqrt_lo(d, ip, err), ip, err) : 0.0;
    }
    return p5_mk(th_lo, th_hi);
}

static HD double p5_xcoth_hi(double x, double ip, int *err)
{
    if (x <= 1e-6) return p5_up1(1.0 + p5_up1(x * x, ip), ip);
    if (x >= 18.0) return p5_up1(x + 1e-12, ip);
    iv ex = p5_eexp(x, ip, err), emx = p5_divp(p5_pt(1.0), ex, ip, err);
    return p5_divp(p5_mul(p5_pt(x), p5_add(ex, emx, ip), ip), p5_sub(ex, emx, ip), ip, err).hi;
}

static HD double p5_coth_hi(double y, double ip, int *err)
{
    if (y >= 18.0) return p5_up1(1.0 + 1e-12, ip);
    iv ey = p5_eexp(y, ip, err), emy = p5_divp(p5_pt(1.0), ey, ip, err);
    return p5_divp(p5_add(ey, emy, ip), p5_sub(ey, emy, ip), ip, err).hi;
}

static HD_NI void p5_airy_osc_eval(double x, double y0, double yp0, double ip, int *err, iv *y_out, iv *yp_out)
{
    iv X = p5_pt(x), X3 = p5_mul(X, p5_mul(X, X, ip), ip);
    iv p0 = p5_pt(y0), p1 = p5_mul(p5_pt(yp0), X, ip);
    iv sum = p5_add(p0, p1, ip);
    iv dsum = p5_pt(yp0);
    double rem_y = 0.0, rem_yp = 0.0;
    for (int k = 1; k <= 18; k++) {
        double d0 = (double)(3 * k) * (double)(3 * k - 1);
        double d1 = (double)(3 * k + 1) * (double)(3 * k);
        p0 = p5_divp(p5_mul(p5_mk(-p0.hi, -p0.lo), X3, ip), p5_pt(d0), ip, err);
        p1 = p5_divp(p5_mul(p5_mk(-p1.hi, -p1.lo), X3, ip), p5_pt(d1), ip, err);
        sum = p5_add(sum, p5_add(p0, p1, ip), ip);
        if (x > 0.0) {
            dsum = p5_add(dsum, p5_add(p5_divp(p5_mul(p5_pt((double)(3 * k)), p0, ip), X, ip, err),
                                       p5_divp(p5_mul(p5_pt((double)(3 * k + 1)), p1, ip), X, ip, err), ip), ip);
        }
        if (k == 18) {
            rem_y = p5_up1(p5_fmax(p5_fabs(p0.lo), p5_fabs(p0.hi)) + p5_fmax(p5_fabs(p1.lo), p5_fabs(p1.hi)), ip);
            rem_yp = (x > 0.0) ? p5_up1(p5_divp(p5_pt(p5_up1(60.0 * rem_y, ip)), X, ip, err).hi, ip) : 0.0;
        }
    }
    *y_out  = p5_mk(p5_dn1(sum.lo - rem_y, ip), p5_up1(sum.hi + rem_y, ip));
    *yp_out = p5_mk(p5_dn1(dsum.lo - rem_yp, ip), p5_up1(dsum.hi + rem_yp, ip));
}

static HD_NI double p5_tau_band_cert_hi(double ma, double dmax_cap, double kap_mu0_lo, int dec_flag, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    double best = 1e300;
    double coth2a = (ma > 0.0) ? p5_coth_hi(2.0 * ma, ip, err) : 0.0;
    for (int m = 5; m <= 300; m += 4) {
        double tc = 0.01 * (double)m;
        iv d_kap = p5_isqrt(p5_divp(p5_mul(C->PI, p5_pt(tc), ip), p5_pt(kap_mu0_lo), ip, err), ip, err);
        double dmax = p5_fmin(dmax_cap, d_kap.hi);
        double xc = p5_xcoth_hi(dmax, ip, err);
        double xc2 = (ma > 0.0) ? p5_fmin(xc, p5_up1(dmax * coth2a, ip)) : xc;
        iv K = p5_mul(p5_pt(0.25), p5_pt(p5_up1(xc + xc2, ip)), ip);
        iv rho = p5_divp(K, p5_mul(C->PI, p5_pt(tc), ip), ip, err);
        if (!(rho.hi < 0.98)) continue;
        iv factor = p5_pt(dec_flag ? 0.5 : 1.5);
        iv tb = p5_add(p5_pt(tc), p5_divp(p5_mul(factor, rho, ip), C->PI, ip, err), ip);
        if (tb.hi < best) best = tb.hi;
    }
    if (!(best < 1e200)) return 1e9;
    return best;
}

static HD_NI int p5_tau_tp_riccati_cert_hi(double mu_ref, double dmax_cap, double kap_ref_lo, const p5_consts_t *C, int *err, double *loss_hi_out)
{
    double ip = C->INF_POS;
    if (!(mu_ref > 0.0 && kap_ref_lo > 0.0)) return 0;
    double best = 1e300;
    double coth2r = p5_coth_hi(2.0 * mu_ref, ip, err);
    for (int m = 66; m <= 138; m += 3) {
        double a0_d = 0.01 * (double)m;
        iv A0 = p5_pt(a0_d);
        iv A02 = p5_mul(A0, A0, ip);
        if (!(A02.hi < 1.98)) continue;
        iv tc = p5_divp(A0, C->PI, ip, err);
        iv d_kap = p5_isqrt(p5_divp(A0, p5_pt(kap_ref_lo), ip, err), ip, err);
        double dmax = p5_fmin(dmax_cap, d_kap.hi);
        iv inv_chi;
        if (dmax <= 1e-6) {
            inv_chi = p5_pt(p5_up1(1.0 + 2.0 * dmax * (1.0 + coth2r), ip));
        } else {
            iv ed = p5_eexp(dmax, ip, err), emd = p5_divp(p5_pt(1.0), ed, ip, err);
            iv sh_d = p5_mul(p5_pt(0.5), p5_sub(ed, emd, ip), ip);
            iv ch_d = p5_mul(p5_pt(0.5), p5_add(ed, emd, ip), ip);
            iv sh_over_d = (dmax <= 0.05) ? p5_add(p5_pt(1.0), p5_mul(p5_pt(0.20), p5_mul(p5_pt(dmax), p5_pt(dmax), ip), ip), ip)
                                          : p5_divp(sh_d, p5_pt(dmax), ip, err);
            inv_chi = p5_mul(sh_over_d, p5_add(ch_d, p5_mul(p5_pt(coth2r), sh_d, ip), ip), ip);
        }
        iv chi_lo = p5_pt(p5_divp(p5_pt(1.0), p5_pt(inv_chi.hi), ip, err).lo);
        iv c13 = p5_sub(p5_divp(p5_pt(1.0), p5_pt(3.0), ip, err), p5_divp(A02, p5_pt(72.0), ip, err), ip);
        if (!(c13.lo > 0.0)) continue;
        iv br_l = p5_sub(p5_pt(1.0), p5_mul(chi_lo, p5_mul(A02, p5_pt(c13.lo), ip), ip), ip);
        double lhs_hi = (br_l.hi <= 0.0) ? 0.0 : p5_mul(p5_pt(0.8), p5_pt(br_l.hi), ip).hi;
        iv chi13 = p5_icbrt(chi_lo, ip, err);
        iv chi23 = p5_mul(p5_pt(chi13.lo), p5_pt(chi13.lo), ip);
        iv a0_13 = p5_icbrt(A0, ip, err);
        iv a0_43 = p5_mul(A0, p5_pt(a0_13.lo), ip);
        iv c12 = p5_sub(p5_pt(0.5), p5_divp(A02, p5_pt(30.0), ip, err), ip);
        if (!(c12.lo > 0.0)) continue;
        double rhs_lo = p5_mul(p5_mul(p5_pt(chi23.lo), p5_pt(a0_43.lo), ip), p5_pt(c12.lo), ip).lo;
        if (!(lhs_hi <= rhs_lo)) continue;
        double xc = p5_xcoth_hi(dmax, ip, err);
        double xc2 = p5_fmin(xc, p5_up1(dmax * coth2r, ip));
        iv rho = p5_divp(p5_mul(p5_pt(0.25), p5_pt(p5_up1(xc + xc2, ip)), ip), A0, ip, err);
        if (!(rho.hi < 0.98)) continue;
        iv e2d = p5_eexp(p5_up1(2.0 * dmax, ip), ip, err), em2d = p5_divp(p5_pt(1.0), e2d, ip, err);
        iv ch2d = p5_mul(p5_pt(0.5), p5_add(e2d, em2d, ip), ip);
        iv sh2d = p5_mul(p5_pt(0.5), p5_sub(e2d, em2d, ip), ip);
        iv R_sh = p5_add(ch2d, p5_mul(p5_pt(coth2r), sh2d, ip), ip);
        iv inv_R2 = p5_divp(p5_pt(1.0), p5_mul(p5_pt(R_sh.hi), p5_pt(R_sh.hi), ip), ip, err);
        iv frac_arg = p5_sub(p5_pt(1.0), p5_pt(inv_R2.lo), ip);
        if (frac_arg.hi < 0.0) frac_arg = p5_pt(0.0);
        iv frac_sh = p5_isqrt(p5_pt(frac_arg.hi), ip, err);
        iv w2_br = p5_add(p5_divp(p5_pt(2.0), p5_pt(3.0), ip, err), p5_mul(p5_pt(2.0), frac_sh, ip), ip);
        iv w2_int = p5_mul(p5_divp(rho, p5_mul(p5_pt(4.0), C->PI, ip), ip, err), w2_br, ip);
        iv loss = p5_add(p5_add(p5_divp(p5_mul(p5_pt(2.0), tc, ip), p5_pt(3.0), ip, err), p5_divp(rho, C->PI, ip, err), ip), w2_int, ip);
        if (loss.hi < best) best = loss.hi;
    }
    if (best < 0.5) { *loss_hi_out = best; return 1; }
    return 0;
}

static HD_NI int p5_tau_tp_zero_cert_hi(double mu_ref, double dmax_cap, double kap_ref_lo, const p5_consts_t *C, int *err, double *loss_hi_out)
{
    double ip = C->INF_POS;
    if (!(mu_ref > 0.0 && kap_ref_lo > 0.0)) return 0;
    iv em4r = p5_eexp(-p5_dn1(4.0 * mu_ref, ip), ip, err);
    iv sh2_norm = p5_mul(p5_pt(0.5), p5_sub(p5_pt(1.0), em4r, ip), ip);
    if (!(sh2_norm.lo > 0.0)) return 0;
    iv alpha_lo_iv = p5_icbrt(p5_mul(p5_mul(p5_pt(kap_ref_lo), p5_pt(kap_ref_lo), ip), p5_pt(sh2_norm.lo), ip), ip, err);
    if (!(alpha_lo_iv.lo > 0.0)) return 0;
    double x_max = 2.345, x_min_base = 1.984, x0p = 1.025;
    double d_z = p5_divp(p5_pt(x_max), p5_pt(alpha_lo_iv.lo), ip, err).hi;
    if (d_z > dmax_cap) d_z = dmax_cap;
    double coth2r = p5_coth_hi(2.0 * mu_ref, ip, err);
    iv inv_chi;
    if (d_z <= 1e-6) {
        inv_chi = p5_pt(p5_up1(1.0 + 2.0 * d_z * (1.0 + coth2r), ip));
    } else {
        iv ed = p5_eexp(d_z, ip, err), emd = p5_divp(p5_pt(1.0), ed, ip, err);
        iv sh_d = p5_mul(p5_pt(0.5), p5_sub(ed, emd, ip), ip);
        iv ch_d = p5_mul(p5_pt(0.5), p5_add(ed, emd, ip), ip);
        iv sh_over_d = (d_z <= 0.05) ? p5_add(p5_pt(1.0), p5_mul(p5_pt(0.20), p5_mul(p5_pt(d_z), p5_pt(d_z), ip), ip), ip)
                                     : p5_divp(sh_d, p5_pt(d_z), ip, err);
        inv_chi = p5_mul(sh_over_d, p5_add(ch_d, p5_mul(p5_pt(coth2r), sh_d, ip), ip), ip);
    }
    iv chi_lo = p5_pt(p5_divp(p5_pt(1.0), p5_pt(inv_chi.hi), ip, err).lo);
    iv sq_inv_chi = p5_isqrt(p5_pt(inv_chi.hi), ip, err);
    iv xm32 = p5_mul(p5_pt(x_max), p5_isqrt(p5_pt(x_max), ip, err), ip);
    iv act_z_hi = p5_divp(p5_mul(p5_pt(sq_inv_chi.hi), p5_mul(p5_divp(p5_pt(2.0), p5_pt(3.0), ip, err), p5_pt(xm32.hi), ip), ip), C->PI, ip, err);
    iv term1 = p5_sub(p5_pt(act_z_hi.hi), p5_pt(0.5), ip);
    iv x0p32 = p5_mul(p5_pt(x0p), p5_isqrt(p5_pt(x0p), ip, err), ip);
    iv act_0p_hi = p5_divp(p5_mul(p5_pt(sq_inv_chi.hi), p5_mul(p5_divp(p5_pt(2.0), p5_pt(3.0), ip, err), p5_pt(x0p32.hi), ip), ip), C->PI, ip, err);
    iv e2d = p5_eexp(p5_up1(2.0 * d_z, ip), ip, err), em2d = p5_divp(p5_pt(1.0), e2d, ip, err);
    iv ch2d = p5_mul(p5_pt(0.5), p5_add(e2d, em2d, ip), ip);
    iv sh2d = p5_mul(p5_pt(0.5), p5_sub(e2d, em2d, ip), ip);
    iv R_sh = p5_add(ch2d, p5_mul(p5_pt(coth2r), sh2d, ip), ip);
    iv xmin32 = p5_mul(p5_pt(x_min_base), p5_isqrt(p5_pt(x_min_base), ip, err), ip);
    iv w_z = p5_divp(p5_pt(R_sh.hi), p5_mul(p5_pt(4.0), p5_mul(p5_pt(xmin32.lo), p5_isqrt(p5_pt(chi_lo.lo), ip, err), ip), ip), ip, err);
    if (!(w_z.hi < 0.98)) return 0;
    iv term2 = p5_divp(p5_pt(w_z.hi), p5_mul(p5_pt(2.0), C->PI, ip), ip, err);
    double loss = p5_up1(term1.hi + term2.hi, ip);
    if (act_0p_hi.hi > loss) loss = act_0p_hi.hi;
    if (loss < 0.5) { *loss_hi_out = loss; return 1; }
    return 0;
}

static HD int p5_tau_tp_best_cert_hi(double mu_ref, double dmax_cap, double kap_ref_lo, const p5_consts_t *C, int *err, double *loss_hi_out)
{
    double l1 = 1e9, l2 = 1e9;
    int o1 = p5_tau_tp_riccati_cert_hi(mu_ref, dmax_cap, kap_ref_lo, C, err, &l1);
    int o2 = p5_tau_tp_zero_cert_hi(mu_ref, dmax_cap, kap_ref_lo, C, err, &l2);
    if (!o1 && !o2) return 0;
    *loss_hi_out = (o1 && (!o2 || l1 < l2)) ? l1 : l2;
    return 1;
}

static HD_NI int p5_angular_airy_band_c_lo(double q_lo, double a_lo_b, double a_hi_b, const p5_consts_t *C, int *err, double *c_out)
{
    double ip = C->INF_POS;
    if (!(q_lo > 2.0 && a_lo_b > -1.0 && a_hi_b < 1.0 && a_lo_b < a_hi_b)) return 0;
    int is_pos = (a_lo_b >= 0.0);
    int is_neg = (a_hi_b <= 0.0);
    if (!is_pos && !is_neg) return 0;

    double amax = is_pos ? a_hi_b : (-a_lo_b);
    iv s2_iv = p5_isqrt(p5_sub(p5_pt(1.0), p5_mul(p5_pt(amax), p5_pt(amax), ip), ip), ip, err);
    if (!(s2_iv.lo > 0.05)) return 0;

    iv eta0_lo_iv = is_pos ? p5_mul(p5_pt(0.5), p5_iacos01(p5_pt(a_hi_b), C, err), ip)
                           : p5_mul(p5_pt(0.5), p5_sub(C->PI, p5_iacos01(p5_pt(-a_hi_b), C, err), ip), ip);
    iv gap_top_lo = is_neg ? p5_mul(p5_pt(0.5), p5_iacos01(p5_pt(-a_lo_b), C, err), ip)
                           : p5_mul(p5_pt(0.5), p5_sub(C->PI, p5_iacos01(p5_pt(a_lo_b), C, err), ip), ip);
    if (!(eta0_lo_iv.lo > 0.01 && gap_top_lo.lo > 0.01)) return 0;

    iv a_lo = p5_mul(p5_pt(4.0), p5_mul(p5_pt(q_lo), p5_pt(s2_iv.lo), ip), ip);
    iv a13_lo = p5_icbrt(a_lo, ip, err);
    double k_dec_hi = is_pos ? 1.0 : p5_divp(p5_pt(1.0), p5_pt(s2_iv.lo), ip, err).hi;
    double cot_hi = p5_divp(p5_pt(amax), p5_pt(s2_iv.lo), ip, err).hi;

    iv g_eta = p5_sub(p5_isqrt(p5_mul(p5_pt(0.5), p5_add(p5_pt(1.0), p5_pt(a_hi_b), ip), ip), ip, err), p5_pt(a_hi_b), ip);
    double g_min = (g_eta.lo < 1.0) ? g_eta.lo : 1.0;
    if (!(g_min > 0.0)) return 0;
    iv p_mid = p5_mul(p5_pt(2.0), p5_mul(p5_pt(q_lo), p5_pt(g_min), ip), ip);
    iv g_lo = p5_isqrt(p5_pt(p_mid.lo), ip, err);
    iv g_et = p5_mul(p5_pt(g_lo.lo), p5_mul(p5_pt(0.5), p5_pt(eta0_lo_iv.lo), ip), ip);
    double dr_ratio_hi = 1e9;
    if (g_et.lo > 0.01) {
        double arg2 = p5_fmin(40.0, p5_dn1(2.0 * g_et.lo, ip));
        iv e2 = p5_eexp(arg2, ip, err), em2 = p5_divp(p5_pt(1.0), e2, ip, err);
        iv sh2 = p5_mul(p5_pt(0.5), p5_sub(e2, em2, ip), ip);
        if (sh2.lo > 0.0) {
            dr_ratio_hi = p5_divp(p5_mul(p5_pt(2.0), p5_pt(g_lo.hi), ip), p5_mul(p5_pt(sh2.lo), p5_pt(a13_lo.lo), ip), ip, err).hi;
        }
    }
    if (!(dr_ratio_hi < 2.0)) return 0;

    double r_norm_hi = p5_up1(p5_mul(p5_pt(0.730), p5_icbrt(p5_pt(k_dec_hi), ip, err), ip).hi + dr_ratio_hi, ip);
    double s_max = p5_divp(p5_pt(3.5), p5_pt(a13_lo.lo), ip, err).hi;
    double chi_lo = 0.0, chi_hi = 1e9, xz_cert = 10.0;
    for (int it = 0; it < 3; it++) {
        if (!(s_max < gap_top_lo.lo && s_max < 0.5)) return 0;
        double sm2 = p5_up1(s_max * s_max, ip);
        double c1 = p5_dn1(1.0 - p5_up1(sm2 / 6.0, ip), ip);
        if (is_pos) {
            double c2 = p5_dn1(1.0 - p5_up1(0.5 * sm2, ip), ip);
            chi_lo = p5_dn1(c1 * c2, ip);
            chi_hi = p5_fmin(p5_divp(p5_pt(1.0), p5_pt(s2_iv.lo), ip, err).hi, p5_up1(1.0 + p5_up1(cot_hi * s_max, ip), ip));
        } else {
            double c2 = p5_dn1(p5_dn1(1.0 - p5_up1(0.5 * sm2, ip), ip) - p5_up1(cot_hi * s_max, ip), ip);
            chi_lo = p5_dn1(c1 * c2, ip);
            chi_hi = 1.0;
        }
        if (!(chi_lo > 0.25)) return 0;
        double rtilde = p5_divp(p5_pt(r_norm_hi), p5_icbrt(p5_pt(chi_lo), ip, err), ip, err).hi;
        double x_lo_s = 1.98, x_hi_s = 2.40;
        iv yv, ypv;
        p5_airy_osc_eval(x_hi_s, 1.0, rtilde, ip, err, &yv, &ypv);
        int tries = 0;
        while (!(yv.hi < 0.0) && tries < 15) {
            x_lo_s = x_hi_s;
            x_hi_s = p5_up1(x_hi_s + 0.15, ip);
            p5_airy_osc_eval(x_hi_s, 1.0, rtilde, ip, err, &yv, &ypv);
            tries++;
        }
        if (!(yv.hi < 0.0)) return 0;
        for (int bs = 0; bs < 6; bs++) {
            double xm = 0.5 * (x_lo_s + x_hi_s);
            p5_airy_osc_eval(xm, 1.0, rtilde, ip, err, &yv, &ypv);
            if (yv.hi < 0.0) x_hi_s = xm; else x_lo_s = xm;
        }
        xz_cert = x_hi_s;
        double sz_hi = p5_divp(p5_pt(xz_cert), p5_mul(p5_icbrt(p5_pt(chi_lo), ip, err), p5_pt(a13_lo.lo), ip), ip, err).hi;
        if (sz_hi <= s_max) { s_max = p5_up1(sz_hi * 1.001, ip); break; }
        s_max = p5_up1(sz_hi * 1.05, ip);
    }
    if (!(s_max < gap_top_lo.lo && chi_lo > 0.25)) return 0;
    if (!(p5_divp(p5_pt(xz_cert), p5_mul(p5_icbrt(p5_pt(chi_lo), ip, err), p5_pt(a13_lo.lo), ip), ip, err).hi <= s_max)) return 0;

    iv Az = p5_mul(p5_isqrt(p5_divp(p5_pt(chi_hi), p5_pt(chi_lo), ip, err), ip, err),
                   p5_mul(p5_divp(p5_pt(2.0), p5_pt(3.0), ip, err), p5_mul(p5_pt(xz_cert), p5_isqrt(p5_pt(xz_cert), ip, err), ip), ip), ip);
    iv cu = p5_divp(p5_mul(p5_pt(chi_lo), p5_pt(1.984), ip), p5_icbrt(p5_pt(chi_hi), ip, err), ip, err);
    iv cu32 = p5_mul(p5_pt(cu.lo), p5_isqrt(p5_pt(cu.lo), ip, err), ip);
    iv Ez1 = p5_divp(p5_pt(1.0), p5_mul(p5_pt(24.0), p5_pt(cu32.lo), ip), ip, err);
    iv Ez2 = p5_divp(p5_pt(1.0),
                     p5_mul(p5_pt(4.0), p5_mul(p5_pt(cu.lo),
                                               p5_mul(p5_icbrt(p5_pt(p5_mul(p5_pt(16.0), p5_mul(p5_pt(s2_iv.lo), p5_pt(s2_iv.lo), ip), ip).lo), ip, err),
                                                      p5_icbrt(p5_isqrt(p5_pt(q_lo), ip, err), ip, err), ip), ip), ip), ip, err);
    iv Ez = p5_add(Ez1, Ez2, ip);
    double c_lo = p5_sub(p5_pt(2.0), p5_mul(p5_divp(p5_pt(2.0), C->PI, ip, err), p5_add(p5_pt(Az.hi), p5_pt(Ez.hi), ip), ip), ip).lo;
    *c_out = c_lo;
    return (c_lo > -0.3185);
}

static HD iv p5_W_out_box_hi(double ma, double hb, double ip, int *err)
{
    iv em2hb = p5_eexp(-p5_up1(2.0 * hb, ip), ip, err);
    iv e4ma  = p5_eexp(-p5_dn1(4.0 * ma, ip), ip, err);
    return p5_divp(p5_mul(p5_sub(p5_pt(1.0), em2hb, ip), p5_add(p5_pt(1.0), p5_mul(e4ma, em2hb, ip), ip), ip), p5_pt(16.0), ip, err);
}

static HD_NI void p5_psi_prof_init(p5_psi_prof_t *pp, double eps2_lo, double ha, double ip, int *err)
{
    iv DY = p5_divp(p5_pt(ha), p5_pt((double)MY_OUT), ip, err);
    pp->dy_lo = DY.lo;
    pp->eps2_sq = p5_mul(p5_pt(eps2_lo), p5_pt(eps2_lo), ip);
    for (int j = 0; j <= MY_OUT; j++) {
        iv t2 = p5_mul(p5_mul(p5_pt(2.0), p5_pt((double)j), ip), DY, ip);
        iv et = p5_eexp_iv(t2, ip, err);
        iv emt = p5_divp(p5_pt(1.0), et, ip, err);
        pp->U_end[j] = p5_add(emt, p5_mul(pp->eps2_sq, et, ip), ip);
        double m1 = p5_mul(p5_pt(2.0), p5_sub(emt, p5_mul(pp->eps2_sq, et, ip), ip), ip).hi;
        pp->M1_hi[j] = (m1 > 1e-12) ? m1 : 1e-12;
    }
    for (int j = 0; j < MY_OUT; j++) {
        iv t2 = p5_mul(p5_mul(p5_pt(2.0), p5_pt((double)j + 0.5), ip), DY, ip);
        iv et = p5_eexp_iv(t2, ip, err);
        iv emt = p5_divp(p5_pt(1.0), et, ip, err);
        pp->U_mid[j] = p5_add(emt, p5_mul(pp->eps2_sq, et, ip), ip);
    }
}

static HD_NI double p5_psi_out_lo(const p5_psi_prof_t *pp, double beta_out, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    iv B2 = p5_mul(p5_pt(2.0), p5_pt(beta_out), ip);
    iv B4 = p5_mul(p5_pt(4.0), p5_pt(beta_out), ip);
    iv C4 = p5_mul(p5_pt(4.0), pp->eps2_sq, ip);
    double s_lo = 0.0;
    for (int j = 0; j < MY_OUT; j++) {
        iv u0 = pp->U_end[j];
        if (u0.lo <= B2.hi) break;
        iv u1 = pp->U_end[j + 1];
        if (u1.lo > B2.hi) {
            iv s1 = p5_add(p5_sub(p5_mul(u1, u1, ip), p5_mul(B4, u1, ip), ip), C4, ip);
            if (s1.lo >= 0.0) {
                double dm = p5_dn1(pp->U_mid[j].lo - B2.hi, ip);
                if (dm > 0.0) s_lo = p5_dn1(s_lo + p5_sqrt_lo(dm, ip, err), ip);
                continue;
            }
            iv s0 = p5_add(p5_sub(p5_mul(u0, u0, ip), p5_mul(B4, u0, ip), ip), C4, ip);
            if (s0.hi <= 0.0) {
                double d0 = p5_dn1(u0.lo - B2.hi, ip);
                double d1 = p5_dn1(u1.lo - B2.hi, ip);
                if (d0 > 0.0 && d1 > 0.0) {
                    s_lo = p5_dn1(s_lo + p5_dn1(0.5 * p5_dn1(p5_sqrt_lo(d0, ip, err) + p5_sqrt_lo(d1, ip, err), ip), ip), ip);
                    continue;
                }
            }
            {
                double d1 = p5_dn1(u1.lo - B2.hi, ip);
                if (d1 > 0.0) s_lo = p5_dn1(s_lo + p5_sqrt_lo(d1, ip, err), ip);
            }
        } else {
            double d0 = p5_dn1(u0.lo - B2.hi, ip);
            if (d0 > 0.0 && pp->dy_lo > 0.0) {
                iv D0 = p5_pt(d0);
                iv num = p5_mul(p5_pt(2.0), p5_mul(D0, p5_isqrt(D0, ip, err), ip), ip);
                iv den = p5_mul(p5_pt(3.0), p5_mul(p5_pt(pp->M1_hi[j]), p5_pt(pp->dy_lo), ip), ip);
                s_lo = p5_dn1(s_lo + p5_divp(num, den, ip, err).lo, ip);
            }
        }
    }
    return p5_divp(p5_mul(p5_pt(pp->dy_lo), p5_pt(s_lo), ip), p5_mul(p5_pt(2.0), C->PI, ip), ip, err).lo;
}

static HD_NI double p5_psi_polar_exact_lo(double beta_out, double rho_hi, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    if (beta_out >= 0.5) return 0.0;
    if (beta_out <= 0.0) {
        double span = p5_dn1(1.0 - rho_hi, ip);
        return (span > 0.0) ? p5_divp(p5_pt(span), p5_mul(p5_pt(2.0), C->PI, ip), ip, err).lo : 0.0;
    }
    iv S2 = p5_mul(p5_pt(2.0), p5_pt(beta_out), ip);
    if (S2.hi >= 1.0) return 0.0;
    iv S = p5_isqrt(S2, ip, err);
    if (rho_hi <= S.lo) {
        iv t1 = p5_isqrt(p5_sub(p5_pt(1.0), S2, ip), ip, err);
        iv ac = p5_iacos01(S, C, err);
        iv diff = p5_sub(t1, p5_mul(S, ac, ip), ip);
        return (diff.lo > 0.0) ? p5_divp(p5_pt(diff.lo), p5_mul(p5_pt(2.0), C->PI, ip), ip, err).lo : 0.0;
    }
    if (rho_hi >= 1.0) return 0.0;
    if (rho_hi <= S.hi) {
        iv SH2 = p5_mul(p5_pt(S.hi), p5_pt(S.hi), ip);
        if (SH2.hi >= 1.0) return 0.0;
        iv t1 = p5_isqrt(p5_sub(p5_pt(1.0), SH2, ip), ip, err);
        iv ac = p5_iacos01(p5_pt(S.hi), C, err);
        iv diff = p5_sub(t1, p5_mul(p5_pt(S.hi), ac, ip), ip);
        return (diff.lo > 0.0) ? p5_divp(p5_pt(diff.lo), p5_mul(p5_pt(2.0), C->PI, ip), ip, err).lo : 0.0;
    }
    double su = S.hi;
    iv SU = p5_pt(su), SU2 = p5_mul(SU, SU, ip);
    iv R0 = p5_pt(rho_hi), R02 = p5_mul(R0, R0, ip);
    if (SU2.hi >= R02.lo) return 0.0;
    iv t1 = p5_isqrt(p5_sub(p5_pt(1.0), SU2, ip), ip, err);
    iv t2 = p5_isqrt(p5_sub(R02, SU2, ip), ip, err);
    iv ac1 = p5_iacos01(SU, C, err);
    iv ac2 = p5_iacos01(p5_divp(SU, R0, ip, err), C, err);
    iv tot = p5_sub(p5_sub(t1, t2, ip), p5_mul(SU, p5_sub(ac1, ac2, ip), ip), ip);
    return (tot.lo > 0.0) ? p5_divp(p5_pt(tot.lo), p5_mul(p5_pt(2.0), C->PI, ip), ip, err).lo : 0.0;
}

static HD double p5_F_paired_2sqrt_lo(double beta, double eps_hi, double ip, int *err)
{
    if (beta <= 0.0) return 0.0;
    if (beta >= eps_hi) {
        double sp = p5_sqrt_lo(p5_dn1(2.0 * p5_dn1(beta + eps_hi, ip), ip), ip, err);
        double sm = p5_sqrt_lo(p5_fmax(0.0, p5_dn1(2.0 * p5_dn1(beta - eps_hi, ip), ip)), ip, err);
        return p5_dn1(0.5 * p5_dn1(sp + sm, ip), ip);
    }
    return p5_dn1(0.5 * p5_sqrt_lo(p5_dn1(2.0 * beta, ip), ip, err), ip);
}

static HD_NI double p5_F_secant_lo(double beta, double eps_hi, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    if (!(beta >= eps_hi && beta > 0.0)) return 0.0;
    double b4_lo = p5_dn1(4.0 * beta, ip);
    double b2_4_lo = p5_dn1(4.0 * p5_dn1(beta * beta, ip), ip);
    double e2_4_hi = p5_up1(4.0 * p5_up1(eps_hi * eps_hi, ip), ip);
    double sum_lo = 0.0;
    for (int j = 0; j < NSEC_F; j++) {
        double ra = p5_dn1(b2_4_lo - p5_up1(e2_4_hi * C->SEC_U_A[j].hi, ip), ip);
        double rb = p5_dn1(b2_4_lo - p5_up1(e2_4_hi * C->SEC_U_B[j].hi, ip), ip);
        double ha = p5_sqrt_lo(p5_dn1(b4_lo + p5_dn1(2.0 * (ra > 0.0 ? p5_sqrt_lo(ra, ip, err) : 0.0), ip), ip), ip, err);
        double hb = p5_sqrt_lo(p5_dn1(b4_lo + p5_dn1(2.0 * (rb > 0.0 ? p5_sqrt_lo(rb, ip, err) : 0.0), ip), ip), ip, err);
        double om = p5_dn1(1.0 - C->SEC_LAM_HI[j].hi, ip);
        double val = p5_dn1(p5_dn1(om * ha, ip) + p5_dn1(C->SEC_LAM_HI[j].hi * hb, ip), ip);
        sum_lo = p5_dn1(sum_lo + val, ip);
    }
    return p5_mul(C->SEC_WEIGHT_LO, p5_pt(sum_lo), ip).lo;
}

static HD_NI double p5_F_tp_trap_lo(double beta, iv eps_box, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    if (!(eps_box.lo > 0.0 && beta > -eps_box.lo && beta <= eps_box.lo)) return 0.0;
    iv r = (beta >= 0.0) ? p5_divp(p5_pt(beta), p5_pt(eps_box.hi), ip, err)
                         : p5_divp(p5_pt(beta), p5_pt(eps_box.lo), ip, err);
    double r_lo = r.lo;
    if (r_lo <= -1.0) return 0.0;
    if (r_lo >= 1.0) r_lo = 1.0;
    iv ac = (r_lo >= 0.0) ? p5_iacos01(p5_pt(r_lo), C, err)
                          : p5_sub(C->PI, p5_iacos01(p5_pt(-r_lo), C, err), ip);
    double eta0_hi = p5_mul(p5_pt(0.5), ac, ip).hi;
    iv HPI = p5_mul(p5_pt(0.5), C->PI, ip);
    double pi2_lo = HPI.lo;
    double pi2_hi = HPI.hi;
    if (!(eta0_hi < pi2_lo)) return 0.0;

    const int NT = 32;
    iv H = p5_divp(p5_sub(p5_pt(pi2_lo), p5_pt(eta0_hi), ip), p5_pt((double)NT), ip, err);
    if (!(H.lo > 0.0)) return 0.0;
    double sum_lo = 0.0;
    double b_half = p5_dn1(0.5 * beta, ip);
    double e_hi_half = p5_up1(0.5 * eps_box.hi, ip);
    double e_lo_half = p5_dn1(0.5 * eps_box.lo, ip);
    for (int j = 1; j <= NT; j++) {
        double th_lo = p5_dn1(2.0 * p5_dn1(eta0_hi + p5_dn1((double)j * H.lo, ip), ip), ip);
        double arg;
        if (j == NT) {
            arg = p5_dn1(b_half + e_lo_half, ip);
        } else if (th_lo <= pi2_hi) {
            double c2_hi = (th_lo <= pi2_lo) ? p5_ecos_pos_iv(p5_pt(th_lo), C, err).hi : p5_up1(pi2_hi - th_lo, ip);
            if (c2_hi < 0.0) c2_hi = 0.0;
            arg = p5_dn1(b_half - p5_up1(e_hi_half * c2_hi, ip), ip);
        } else {
            double rem_hi = p5_sub(C->PI, p5_pt(th_lo), ip).hi;
            if (rem_hi < 0.0) rem_hi = 0.0;
            double neg_c2_lo = p5_ecos_pos_iv(p5_pt(rem_hi), C, err).lo;
            if (neg_c2_lo < 0.0) neg_c2_lo = 0.0;
            arg = p5_dn1(b_half + p5_dn1(e_lo_half * neg_c2_lo, ip), ip);
        }
        double fv = (arg > 0.0) ? p5_sqrt_lo(arg, ip, err) : 0.0;
        double wt = (j == NT) ? 0.5 : 1.0;
        sum_lo = p5_dn1(sum_lo + p5_dn1(wt * fv, ip), ip);
    }
    return p5_divp(p5_mul(p5_pt(4.0), p5_mul(p5_pt(H.lo), p5_pt(sum_lo), ip), ip), C->PI, ip, err).lo;
}

static HD_NI double p5_F_over_kap_lo(double beta, iv eps_box, const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    iv B = p5_pt(beta);
    double sum_lo = 0.0;
    for (int j = 0; j < NQ_FAST; j++) {
        iv arg = p5_sub(B, p5_mul(eps_box, C->COS2_FAST[j], ip), ip);
        if (arg.lo > 0.0) sum_lo = p5_dn1(sum_lo + p5_sqrt_lo(arg.lo, ip, err), ip);
    }
    iv denom = p5_mul(C->PI, C->SQRT2, ip);
    return p5_divp(p5_mul(p5_pt(C->QW_FAST.lo), p5_pt(sum_lo), ip), denom, ip, err).lo;
}

static HD double p5_F_fast_accurate_lo(double bk, iv eps2_box, const p5_consts_t *C, int *err)
{
    double ehi = eps2_box.hi;
    if (bk >= ehi) {
        if (ehi <= 0.005 * bk) return p5_F_paired_2sqrt_lo(bk, ehi, C->INF_POS, err);
        double fs = p5_F_secant_lo(bk, ehi, C, err);
        double fp = p5_F_paired_2sqrt_lo(bk, ehi, C->INF_POS, err);
        return (fs > fp) ? fs : fp;
    }
    double ft = p5_F_tp_trap_lo(bk, eps2_box, C, err);
    double fo = p5_F_over_kap_lo(bk, eps2_box, C, err);
    return (ft > fo) ? ft : fo;
}

static HD_NI int p5_bulk_unimodal_tau_hi(double beta_out, double ko, double eps2_lo, double eps2_hi,
                                      double eps1_lo, double eps1_hi, double rho_lo, double rho_hi,
                                      const p5_consts_t *C, int *err, double *tau_out)
{
    double ip = C->INF_POS;
    double q_lo = p5_dn1(0.25 * p5_dn1(eps2_lo * p5_dn1(ko * ko, ip), ip), ip);
    if (beta_out < eps2_lo && q_lo > 0.0) {
        double alpha_hi = (beta_out >= 0.0) ? p5_divp(p5_pt(beta_out), p5_pt(eps2_lo), ip, err).hi
                                            : p5_divp(p5_pt(beta_out), p5_pt(eps2_hi), ip, err).hi;
        if (alpha_hi < 0.9999) {
            if (alpha_hi < -1.0) alpha_hi = -1.0;
            iv A = p5_pt(alpha_hi);
            iv xs = p5_add(p5_mk(-alpha_hi, -alpha_hi), p5_isqrt(p5_add(p5_mul(A, A, ip), p5_pt(3.0), ip), ip, err), ip);
            iv X1 = p5_mul(p5_pt(0.5), p5_add(p5_divp(p5_pt(1.0), p5_pt(eps1_hi), ip, err), p5_pt(eps1_hi), ip), ip);
            iv Xu = (X1.lo > xs.hi) ? X1 : xs;
            iv num = p5_isqrt(p5_sub(p5_mul(Xu, Xu, ip), p5_pt(1.0), ip), ip, err);
            iv d = p5_sub(Xu, A, ip);
            if (d.lo > 0.0) {
                iv d32 = p5_mul(p5_pt(d.lo), p5_isqrt(p5_pt(d.lo), ip, err), ip);
                iv wmax = p5_divp(p5_pt(num.hi), p5_mul(p5_pt(2.0), p5_mul(p5_isqrt(p5_mul(p5_pt(2.0), p5_pt(q_lo), ip), ip, err), p5_pt(d32.lo), ip), ip), ip, err);
                if (wmax.hi < 0.95) {
                    *tau_out = p5_up1(0.6405 * wmax.hi, ip);
                    return 1;
                }
            }
        }
    }
    if (beta_out >= eps2_hi) {
        double beta_in_lo = p5_dn1(0.5 * p5_dn1(p5_dn1(rho_lo * rho_lo, ip) * p5_dn1(1.0 + p5_dn1(eps1_lo * eps1_lo, ip), ip), ip), ip);
        double gap = p5_dn1(beta_in_lo - beta_out, ip);
        if (gap > 0.0) {
            double num = p5_up1(p5_up1(rho_hi * rho_hi, ip) * p5_up1(1.0 - p5_dn1(eps1_lo * eps1_lo, ip), ip), ip);
            double den = p5_dn1(p5_dn1(2.0 * C->SQRT2.lo, ip) * p5_dn1(ko * p5_dn1(gap * p5_sqrt_lo(gap, ip, err), ip), ip), ip);
            if (den > 0.0) {
                double w1 = p5_up1(num / den, ip);
                if (w1 < 0.95) {
                    *tau_out = p5_divp(p5_mul(p5_pt(1.5), p5_pt(w1), ip), C->PI, ip, err).hi;
                    return 1;
                }
            }
        }
    }
    return 0;
}

static HD_NI int64_t p5_m_analytic_lo(double beta, double f_ok, iv eps_box, double k2_lo, double one_p_q_hi,
                                   double ko, double inv_ko_hi, const double c_ang_b[8],
                                   const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    int64_t res = (beta >= 0.0) ? 1 : 0;
    double b_lo = p5_dn1(0.5 * p5_dn1(k2_lo * beta, ip), ip);
    if (b_lo >= one_p_q_hi && 3 > res) res = 3;

    double d2q = p5_dn1(p5_dn1(0.5 * beta, ip) - p5_up1(0.5 * eps_box.hi, ip), ip);
    if (d2q > 0.0) {
        double sq_diff = p5_sqrt_lo(d2q, ip, err);
        int64_t c_cmp = 1 + 2 * (int64_t)p5_dn1(ko * sq_diff, ip);
        if (c_cmp > res) res = c_cmp;
    }

    double F_lo = p5_dn1(ko * f_ok, ip);
    double e_use = C->E_ANG.hi;

    double dlo = p5_dn1(beta - eps_box.hi, ip);
    if (dlo > 0.0) {
        double den = p5_dn1(C->SQRT2.lo * p5_dn1(dlo * p5_sqrt_lo(dlo, ip, err), ip), ip);
        if (den > 0.0) {
            double inv_d32 = p5_up1(eps_box.hi / den, ip);
            double w_hi = p5_up1(inv_d32 * inv_ko_hi, ip);
            if (w_hi < 0.98) {
                double d_hi = p5_up1(0.7427231 * w_hi, ip);
                double arg_fl = p5_dn1(p5_dn1(0.5 * F_lo, ip) - d_hi, ip);
                if (arg_fl >= 0.0) {
                    int64_t m_sh = 1 + 2 * (int64_t)arg_fl;
                    if (m_sh > res) res = m_sh;
                }
                double er_hi = p5_up1(1.0 + p5_up1(2.0 * d_hi, ip), ip);
                if (er_hi < e_use) e_use = er_hi;
            }
        }
    }

    if (beta <= eps_box.lo) {
        double arg_tp = p5_dn1(p5_dn1(0.5 * F_lo, ip) - 0.3185, ip);
        if (arg_tp >= 0.0) {
            int64_t m_tp = 2 * (int64_t)arg_tp;
            if (m_tp > res) res = m_tp;
        }
        if (beta >= -eps_box.lo) {
            const double AB[9] = {-0.95, -0.85, -0.65, -0.35, 0.0, 0.35, 0.65, 0.85, 0.95};
            double a_l = (beta >= 0.0) ? p5_dn1(beta / eps_box.hi, ip) : p5_dn1(beta / eps_box.lo, ip);
            double a_h = (beta >= 0.0) ? p5_up1(beta / eps_box.lo, ip) : p5_up1(beta / eps_box.hi, ip);
            if (a_l >= -0.95 && a_h <= 0.95) {
                double c_a = 1e9;
                for (int ib = 0; ib < 8; ib++) {
                    if (a_h >= AB[ib] && a_l <= AB[ib + 1]) {
                        if (c_ang_b[ib] < c_a) c_a = c_ang_b[ib];
                    }
                }
                if (c_a < 1e8 && c_a > -0.3185) {
                    double arg_a = p5_dn1(p5_dn1(0.5 * F_lo, ip) + c_a, ip);
                    if (arg_a >= 0.0) {
                        int64_t m_a = 2 * (int64_t)arg_a;
                        if (m_a > res) res = m_a;
                    }
                }
            }
        }
    }

    double rem = p5_dn1(F_lo - e_use, ip);
    if (rem > 0.0) {
        int64_t m_ph = (int64_t)rem;
        if ((double)m_ph < rem) m_ph++;
        if (m_ph > res) res = m_ph;
    }
    return res;
}

static HD double p5_psi_eval(double b, const p5_psi_prof_t *pp, double rho_hi, int use_exact, double eps2_hi, const p5_consts_t *C, int *err)
{
    double p_pol = p5_psi_polar_exact_lo(b, rho_hi, C, err);
    if (use_exact || b <= p5_up1(4.0 * eps2_hi, C->INF_POS)) {
        double p_out = p5_psi_out_lo(pp, b, C, err);
        return (p_out > p_pol) ? p_out : p_pol;
    }
    return p_pol;
}

/* Exact deterministic binary search on [b_lo, b_hi] using coarse table [0..NCOARSE] + 9 bisection steps!
 * Effective resolution = 512 * 512 = 262,144 (4x sharper than Stage 4's 65,536 table, zero 4MB array!).
 * Returns 1 and writes *b_out if psi(b_min_allowed) >= target, else 0. */
static HD int p5_solve_b_from_psi(double target, double b_lo_cap, double b_hi_cap,
                                  const double b_c[NCOARSE + 1], const double psi_c[NCOARSE + 1],
                                  const p5_psi_prof_t *pp, double rho_hi, int use_exact, double eps2_hi,
                                  const p5_consts_t *C, int *err, double *b_out)
{
    if (b_lo_cap > b_hi_cap) return 0;
    /* Find coarse index bracketing b_lo_cap and b_hi_cap */
    int i_lo = 0, i_hi = NCOARSE;
    {
        int l = 0, h = NCOARSE;
        while (l < h) { int m = (l + h) >> 1; if (b_c[m] < b_lo_cap) l = m + 1; else h = m; }
        i_lo = l;
        l = 0; h = NCOARSE;
        while (l < h) { int m = (l + h + 1) >> 1; if (b_c[m] <= b_hi_cap) l = m; else h = m - 1; }
        i_hi = l;
    }
    /* First check at b_lo_cap directly if i_lo > 0 and b_c[i_lo] > b_lo_cap */
    double lo_b, hi_b;
    if (i_lo <= i_hi && psi_c[i_lo] >= target) {
        if (psi_c[i_hi] >= target) {
            lo_b = b_c[i_hi];
            hi_b = b_hi_cap;
        } else {
            int l = i_lo, h = i_hi;
            while (l + 1 < h) {
                int m = (l + h) >> 1;
                if (psi_c[m] >= target) l = m; else h = m;
            }
            lo_b = b_c[l];
            hi_b = b_c[h];
        }
    } else {
        /* Since psi is decreasing, if i_lo > 0 and psi_c[i_lo - 1] < target, then psi(b_lo_cap) < target! */
        if (i_lo > 0 && psi_c[i_lo - 1] < target) return 0;
        if (p5_psi_eval(b_lo_cap, pp, rho_hi, use_exact, eps2_hi, C, err) < target) return 0;
        lo_b = b_lo_cap;
        hi_b = (i_lo <= NCOARSE && b_c[i_lo] < b_hi_cap) ? b_c[i_lo] : b_hi_cap;
    }
    /* 7 exact deterministic bisection steps (512 * 128 = 65,536 effective resolution) */
    for (int it = 0; it < 6; it++) {
        double mid = 0.5 * (lo_b + hi_b);
        if (p5_psi_eval(mid, pp, rho_hi, use_exact, eps2_hi, C, err) >= target) lo_b = mid;
        else hi_b = mid;
    }
    if (lo_b < b_lo_cap) lo_b = b_lo_cap;
    if (lo_b > b_hi_cap) lo_b = b_hi_cap;
    *b_out = lo_b;
    return 1;
}

/* Slab state computed once per ko (shared by all 32 warp lanes on GPU, or single thread on CPU!) */
typedef struct {
    double ma, mb, ha, hb;
    double mu2_lo, mu2_hi;
    double eps1_lo, eps1_hi, eps2_lo, eps2_hi;
    iv eps2_box, W_out_c;
    double rho_lo, rho_hi;
    double b_min, beta_top, beta_tp_start, beta_in_lo;
    int use_exact_psi;
    double mu_gap_ref, beta_gap_start;
    double b_tier[NTIERS];
    double h_tiers[NTIERS];
    int use_inner_D0;
    double D0_in_hi, tau_bulk_base;
    /* Updated per slab / when ko >= 1.04*ko_last_tau */
    double L_tp_all, L_gap;
    double L_tier[NTIERS];
    double c_ang_b[8];
    double ko_last_tau;
    /* Updated every slab */
    int bulk_ok;
    double tau_bulk, beta_bulk;
    double tau_unim[3], b_unim[3];
    int unim_ok[3];
    double inv_ko_hi, k2_lo, one_p_q_hi;
    int n_top;
} p5_box_state_t;

static HD void p5_box_state_init(p5_box_state_t *S, p5_psi_prof_t *pp,
                                 double b_c[NCOARSE + 1], double psi_c[NCOARSE + 1],
                                 double ma, double mb, double ha, double hb,
                                 const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    S->ma = ma; S->mb = mb; S->ha = ha; S->hb = hb;
    S->W_out_c = p5_pt(p5_W_out_box_hi(ma, hb, ip, err).hi);
    S->mu2_lo = p5_dn1(ma + ha, ip);
    S->mu2_hi = p5_up1(mb + hb, ip);
    S->eps1_lo = p5_eexp(-p5_up1(2.0 * mb, ip), ip, err).lo;
    S->eps1_hi = (ma <= 0.0) ? 1.0 : p5_fmin(1.0, p5_eexp(-p5_dn1(2.0 * ma, ip), ip, err).hi);
    S->eps2_lo = p5_eexp(-p5_up1(2.0 * S->mu2_hi, ip), ip, err).lo;
    S->eps2_hi = p5_fmin(1.0, p5_eexp(-p5_dn1(2.0 * S->mu2_lo, ip), ip, err).hi);
    S->eps2_box = p5_mk(S->eps2_lo, S->eps2_hi);
    iv eps1_lo_sq = p5_mul(p5_pt(S->eps1_lo), p5_pt(S->eps1_lo), ip);
    iv eps1_hi_sq = p5_mul(p5_pt(S->eps1_hi), p5_pt(S->eps1_hi), ip);
    S->rho_lo = p5_eexp(-p5_up1(hb, ip), ip, err).lo;
    S->rho_hi = p5_eexp(-p5_dn1(ha, ip), ip, err).hi;

    p5_psi_prof_init(pp, S->eps2_lo, ha, ip, err);
    S->b_min = -S->eps2_lo;
    S->beta_top = 0.5 * pp->U_end[0].lo;
    S->beta_tp_start = p5_up1(0.5 * p5_mul(p5_mul(p5_pt(S->rho_hi), p5_pt(S->rho_hi), ip), p5_add(p5_pt(1.0), eps1_hi_sq, ip), ip).hi, ip);
    S->beta_in_lo = p5_dn1(0.5 * p5_mul(p5_mul(p5_pt(S->rho_lo), p5_pt(S->rho_lo), ip), p5_add(p5_pt(1.0), eps1_lo_sq, ip), ip).lo, ip);
    S->use_exact_psi = (S->eps2_lo > 0.004) ? 1 : 0;

    int n_neg = (S->b_min < 0.0) ? (NCOARSE / 8) : 0;
    int n_pos = NCOARSE - n_neg;
    for (int k = 0; k <= NCOARSE; k++) {
        double bk;
        if (k <= n_neg && n_neg > 0) {
            bk = (k == 0) ? S->b_min : ((k == n_neg) ? 0.0 : (S->b_min * (double)(n_neg - k)) / (double)n_neg);
        } else {
            double t = (double)(k - n_neg) / (double)n_pos;
            bk = (k == NCOARSE) ? S->beta_top : (S->beta_top * t * t);
        }
        if (k > 0 && bk < b_c[k - 1]) bk = b_c[k - 1];
        if (bk > S->beta_top) bk = S->beta_top;
        b_c[k] = bk;
        psi_c[k] = p5_psi_eval(bk, pp, S->rho_hi, S->use_exact_psi, S->eps2_hi, C, err);
    }

    double dm_gap = (ma >= 0.30) ? p5_fmin(0.18, 0.5 * (ma - 0.12)) : 0.0;
    S->mu_gap_ref = (dm_gap > 0.0) ? p5_dn1(ma - dm_gap, ip) : -1.0;
    S->beta_gap_start = 1e300;
    if (S->mu_gap_ref >= 0.12) {
        iv emg = p5_eexp(p5_up1(2.0 * S->mu_gap_ref, ip), ip, err);
        iv emmg = p5_divp(p5_pt(1.0), emg, ip, err);
        iv ch2g = p5_mul(p5_pt(0.5), p5_add(emg, emmg, ip), ip);
        S->beta_gap_start = p5_mul(p5_pt(S->eps2_hi), ch2g, ip).hi;
    }

    const double ht_init[NTIERS] = {0.30, 0.60, 1.00, 1.50, 2.10, 2.80, 3.60, 1e9};
    for (int t = 0; t < NTIERS; t++) {
        S->h_tiers[t] = (t == NTIERS - 1) ? hb : ht_init[t];
        double ht = (S->h_tiers[t] < ha) ? S->h_tiers[t] : ha;
        iv em2ht = p5_eexp(-p5_dn1(2.0 * ht, ip), ip, err), e2ht = p5_eexp(p5_up1(2.0 * ht, ip), ip, err);
        double bt = p5_up1(0.5 * p5_add(em2ht, p5_mul(p5_mul(p5_pt(S->eps2_hi), p5_pt(S->eps2_hi), ip), e2ht, ip), ip).hi, ip);
        if (bt < S->beta_tp_start) bt = S->beta_tp_start;
        if (ma < 0.12) {
            iv ch024 = p5_mul(p5_pt(0.5), p5_add(p5_eexp(0.24, ip, err), p5_eexp(-0.24, ip, err), ip), ip);
            double b012 = p5_mul(p5_pt(S->eps2_hi), ch024, ip).hi;
            if (bt < b012) bt = b012;
        }
        S->b_tier[t] = bt;
        S->L_tier[t] = 1e9;
    }

    iv LB = p5_pt(3.0);
    iv lb32 = p5_mul(LB, p5_isqrt(LB, ip, err), ip);
    S->use_inner_D0 = (ma >= 0.28) ? 1 : 0;
    if (S->use_inner_D0) {
        iv sh2_1 = p5_mul(p5_pt(0.5), p5_sub(p5_pt(1.0), eps1_lo_sq, ip), ip);
        S->D0_in_hi = p5_mul(LB, p5_icbrt(p5_mul(sh2_1, sh2_1, ip), ip, err), ip).hi;
        S->tau_bulk_base = p5_divp(p5_pt(3.0), p5_mul(p5_mul(p5_pt(8.0), C->PI, ip), lb32, ip), ip, err).hi;
    } else {
        iv e2hb = p5_eexp(p5_up1(2.0 * hb, ip), ip, err), em2hb = p5_divp(p5_pt(1.0), e2hb, ip, err);
        iv sh2_2 = p5_mul(p5_pt(0.5), p5_sub(e2hb, p5_mul(eps1_lo_sq, em2hb, ip), ip), ip);
        S->D0_in_hi = p5_mul(LB, p5_icbrt(p5_mul(sh2_2, sh2_2, ip), ip, err), ip).hi;
        S->tau_bulk_base = p5_divp(p5_pt(7.0), p5_mul(p5_mul(p5_pt(24.0), C->PI, ip), lb32, ip), ip, err).hi;
    }
    S->ko_last_tau = -1.0;
    S->L_tp_all = 1e9;
    S->L_gap = 1e9;
    for (int ib = 0; ib < 8; ib++) S->c_ang_b[ib] = -1.0;
}

static HD_NI void p5_box_prepare_slab(p5_box_state_t *S, double ko, double psi_0, int force_tau,
                                   const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    double kap_in_lo = p5_mul(p5_pt(ko), p5_pt(S->rho_lo), ip).lo;
    iv KIN = p5_pt(kap_in_lo);
    iv k13 = p5_icbrt(KIN, ip, err);
    iv k23 = p5_mul(p5_pt(k13.lo), p5_pt(k13.lo), ip);

    S->bulk_ok = (kap_in_lo > 2.0) ? 1 : 0;
    S->tau_bulk = S->tau_bulk_base;
    if (S->bulk_ok && S->use_inner_D0) {
        iv s1 = p5_mul(p5_pt(0.5), p5_sub(p5_pt(1.0), p5_pt(S->eps1_hi), ip), ip);
        if (!(s1.lo > 0.0)) S->bulk_ok = 0;
        else {
            iv w_low = p5_divp(p5_mul(C->SQRT2, p5_pt(S->eps1_hi), ip),
                               p5_mul(p5_mul(p5_pt(2.0), KIN, ip), p5_mul(s1, p5_mul(s1, s1, ip), ip), ip), ip, err);
            if (!(w_low.hi < 0.98)) S->bulk_ok = 0;
            else {
                double tb_alt = p5_divp(p5_mul(p5_pt(1.5), w_low, ip), C->PI, ip, err).hi;
                if (tb_alt > S->tau_bulk) S->tau_bulk = tb_alt;
            }
        }
    }
    S->beta_bulk = -1e300;
    if (S->bulk_ok) {
        double shift_b = p5_divp(p5_mul(p5_pt(2.0), p5_mul(p5_pt(S->D0_in_hi), p5_mul(p5_pt(S->rho_hi), p5_pt(S->rho_hi), ip), ip), ip),
                                 p5_pt(k23.lo), ip, err).hi;
        S->beta_bulk = p5_dn1(S->beta_in_lo - shift_b, ip);
        if (!(S->beta_bulk > S->b_min)) S->bulk_ok = 0;
    }

    double sq_q = p5_sqrt_lo(p5_fmax(1.0, 0.25 * S->eps2_lo * ko * ko), ip, err);
    double c_g = p5_cbrt_hi(p5_up1(p5_up1(S->rho_hi * S->rho_hi, ip) / p5_fmax(1.0, ko), ip), ip, err);
    double gap3 = p5_up1(0.8 * c_g * c_g, ip);
    double b_cands[3];
    b_cands[0] = p5_dn1(S->eps2_lo * (1.0 - p5_fmin(0.9, 6.0 / sq_q)), ip);
    b_cands[1] = p5_dn1(S->eps2_lo * (1.0 - p5_fmin(0.9, 1.8 / sq_q)), ip);
    b_cands[2] = p5_dn1(S->beta_in_lo - gap3, ip);
    for (int iu = 0; iu < 3; iu++) {
        S->unim_ok[iu] = 0; S->tau_unim[iu] = 1e9; S->b_unim[iu] = -1e300;
        double bu = b_cands[iu];
        if (bu > S->b_min && bu < S->beta_in_lo) {
            double tu = 1e9;
            if (p5_bulk_unimodal_tau_hi(bu, ko, S->eps2_lo, S->eps2_hi, S->eps1_lo, S->eps1_hi, S->rho_lo, S->rho_hi, C, err, &tu)) {
                S->unim_ok[iu] = 1; S->tau_unim[iu] = tu; S->b_unim[iu] = bu;
            }
        }
    }

    if (force_tau || S->ko_last_tau < 0.0 || ko >= 1.04 * S->ko_last_tau) {
        S->L_tp_all = 1e9;
        double km0_min = p5_mul(p5_pt(ko), p5_pt(p5_eexp(-p5_up1(S->mu2_hi, ip), ip, err).lo), ip).lo;
        if (km0_min > 0.0) {
            double tb = p5_tau_band_cert_hi(S->ma, p5_up1(S->hb + S->mb, ip), km0_min, 0, C, err);
            if (tb < 1e8) S->L_tp_all = p5_up1(0.5 + tb, ip);
        }
        S->L_gap = S->L_tp_all;
        if (S->beta_gap_start < S->beta_top && S->mu_gap_ref >= 0.12) {
            double kap_gap_lo = p5_mul(p5_pt(ko), p5_pt(p5_eexp(-p5_up1(S->hb + S->mb - S->mu_gap_ref, ip), ip, err).lo), ip).lo;
            double dmax_gap = p5_up1(S->mu2_hi - S->mu_gap_ref, ip);
            double l_rg = 1e9;
            if (p5_tau_tp_best_cert_hi(S->mu_gap_ref, dmax_gap, kap_gap_lo, C, err, &l_rg) && l_rg < S->L_gap) S->L_gap = l_rg;
        }
        for (int t = 0; t < NTIERS; t++) {
            S->L_tier[t] = S->L_tp_all;
            if (S->b_tier[t] >= S->beta_top) continue;
            double ht = (S->h_tiers[t] < S->hb) ? S->h_tiers[t] : S->hb;
            double mu_ref = (S->ma >= 0.12) ? S->ma : 0.12;
            double m_from_ht = p5_dn1(S->mu2_lo - ht, ip);
            if (m_from_ht > mu_ref) mu_ref = m_from_ht;
            double kap_ref = p5_mul(p5_pt(ko), p5_pt(p5_eexp(-p5_up1(ht, ip), ip, err).lo), ip).lo;
            double l_ric = 1e9;
            if (p5_tau_tp_best_cert_hi(mu_ref, ht, kap_ref, C, err, &l_ric) && l_ric < S->L_tier[t]) {
                S->L_tier[t] = l_ric;
            } else {
                double tb_dn = p5_up1(0.5 + p5_tau_band_cert_hi(mu_ref, ht, kap_ref, 1, C, err), ip);
                if (tb_dn < S->L_tier[t]) S->L_tier[t] = tb_dn;
            }
        }
        for (int t = NTIERS - 1; t >= 1; t--) {
            if (S->b_tier[t] <= S->b_tier[t - 1] && S->L_tier[t] < S->L_tier[t - 1]) S->L_tier[t - 1] = S->L_tier[t];
        }
        {
            const double AB[9] = {-0.95, -0.85, -0.65, -0.35, 0.0, 0.35, 0.65, 0.85, 0.95};
            double q_lo_cur = p5_dn1(0.25 * p5_dn1(S->eps2_lo * p5_dn1(ko * ko, ip), ip), ip);
            for (int ib = 0; ib < 8; ib++) {
                double ca = -1.0;
                S->c_ang_b[ib] = (q_lo_cur > 15.0 && p5_angular_airy_band_c_lo(q_lo_cur, AB[ib], AB[ib + 1], C, err, &ca)) ? ca : -1.0;
            }
        }
        S->ko_last_tau = ko;
    }

    S->inv_ko_hi = p5_up1(1.0 / ko, ip);
    S->k2_lo = p5_dn1(ko * ko, ip);
    double k2_hi = p5_up1(ko * ko, ip);
    double q_hi = p5_up1(0.25 * p5_up1(S->eps2_hi * k2_hi, ip), ip);
    S->one_p_q_hi = p5_up1(1.0 + q_hi, ip);
    S->n_top = (int)(psi_0 * ko + 2.0);
}

/* Single mode n evaluation - completely independent across n, 100% deterministic & bit-exact! */
static HD_NI int64_t p5_eval_mode_n(int n, double ko, const p5_box_state_t *S, const p5_psi_prof_t *pp,
                                 const double b_c[NCOARSE + 1], const double psi_c[NCOARSE + 1],
                                 const p5_consts_t *C, int *err)
{
    double ip = C->INF_POS;
    int have = 0;
    double best_b = -1e300;
    double best_L = 1e300;
    double cand_b = 0.0;

    for (int t = 0; t < NTIERS; t++) {
        if (S->b_tier[t] < S->beta_top && S->L_tier[t] < 1e8) {
            double tt = p5_up1(p5_up1((double)n + S->L_tier[t], ip) * S->inv_ko_hi, ip);
            if (p5_solve_b_from_psi(tt, S->b_tier[t], S->beta_top, b_c, psi_c, pp, S->rho_hi, S->use_exact_psi, S->eps2_hi, C, err, &cand_b)) {
                if (!have || cand_b > best_b) { best_b = cand_b; best_L = S->L_tier[t]; have = 1; }
                break;
            }
        }
    }
    if (S->beta_gap_start < S->beta_top && S->L_gap < 1e8 && (!have || S->L_gap < best_L)) {
        double tg = p5_up1(p5_up1((double)n + S->L_gap, ip) * S->inv_ko_hi, ip);
        double lo_lim = (have && best_b > S->beta_gap_start) ? best_b : S->beta_gap_start;
        if (p5_solve_b_from_psi(tg, lo_lim, S->beta_top, b_c, psi_c, pp, S->rho_hi, S->use_exact_psi, S->eps2_hi, C, err, &cand_b)) {
            if (!have || cand_b > best_b) { best_b = cand_b; have = 1; }
        }
    }
    if (S->L_tp_all < 1e8 && (!have || S->L_tp_all < best_L)) {
        double t2 = p5_up1(p5_up1((double)n + S->L_tp_all, ip) * S->inv_ko_hi, ip);
        double lo_lim = (have && best_b > S->b_min) ? best_b : S->b_min;
        if (p5_solve_b_from_psi(t2, lo_lim, S->beta_top, b_c, psi_c, pp, S->rho_hi, S->use_exact_psi, S->eps2_hi, C, err, &cand_b)) {
            if (!have || cand_b > best_b) { best_b = cand_b; have = 1; }
        }
    }
    for (int iu = 0; iu < 3; iu++) {
        if (S->unim_ok[iu] && (!have || S->b_unim[iu] > best_b)) {
            double tb = p5_up1(p5_up1((double)n + S->tau_unim[iu], ip) * S->inv_ko_hi, ip);
            double lo_lim = (have && best_b > S->b_min) ? best_b : S->b_min;
            if (p5_solve_b_from_psi(tb, lo_lim, S->b_unim[iu], b_c, psi_c, pp, S->rho_hi, S->use_exact_psi, S->eps2_hi, C, err, &cand_b)) {
                if (!have || cand_b > best_b) { best_b = cand_b; have = 1; }
            }
        }
    }
    if (S->bulk_ok && (!have || S->beta_bulk > best_b)) {
        double t1 = p5_up1(p5_up1((double)n + S->tau_bulk, ip) * S->inv_ko_hi, ip);
        double lo_lim = (have && best_b > S->b_min) ? best_b : S->b_min;
        if (p5_solve_b_from_psi(t1, lo_lim, S->beta_bulk, b_c, psi_c, pp, S->rho_hi, S->use_exact_psi, S->eps2_hi, C, err, &cand_b)) {
            if (!have || cand_b > best_b) { best_b = cand_b; have = 1; }
        }
    }
    if (!have) return 0;
    double f_use = p5_F_fast_accurate_lo(best_b, S->eps2_box, C, err);
    return p5_m_analytic_lo(best_b, f_use, S->eps2_box, S->k2_lo, S->one_p_q_hi, ko, S->inv_ko_hi, S->c_ang_b, C, err);
}

/* CPU reference driver for one box (exact bit-for-bit match to the CUDA warp kernel!).
 * Early-split threshold `min_step_ratio`: e.g. 1.00025 during wavefront BFS (0.0 -> 1.000001 for max reach). */
static HD p5_box_res_t p5_run_box_cpu(p5_box_task_t task, double min_step_ratio, int max_slabs, const p5_consts_t *C)
{
    double ip = C->INF_POS;
    int err = 0;
    p5_box_res_t out;
    out.ok = 0; out.err = 0; out.slabs = 0; out._pad = 0; out.ko_reached = task.ko_start;

    p5_box_state_t S;
    p5_psi_prof_t pp;
    double b_c[NCOARSE + 1], psi_c[NCOARSE + 1];
    p5_box_state_init(&S, &pp, b_c, psi_c, task.ma, task.mb, task.ha, task.hb, C, &err);

    double k_zero = p5_isqrt(p5_divp(p5_pt(1.0), S.W_out_c, ip, &err), ip, &err).lo;
    double ko = (task.ko_start > k_zero) ? task.ko_start : k_zero;
    int slabs = 0;

    while (ko < task.ko_target && slabs < max_slabs) {
        int force_tau = 0;
    retry_slab:
        p5_box_prepare_slab(&S, ko, psi_c[0], force_tau, C, &err);
        int64_t N_tot = 0;
        for (int n = 0; n < S.n_top; n++) {
            N_tot += p5_eval_mode_n(n, ko, &S, &pp, b_c, psi_c, C, &err);
        }
        double W_cur = p5_mul(S.W_out_c, p5_mul(p5_pt(ko), p5_pt(ko), ip), ip).hi;
        if (!((double)N_tot > W_cur)) {
            if (!force_tau && S.ko_last_tau < ko) { force_tau = 1; goto retry_slab; }
            break;
        }
        double knext = p5_isqrt(p5_divp(p5_pt((double)N_tot), S.W_out_c, ip, &err), ip, &err).lo;
        while (p5_mul(S.W_out_c, p5_mul(p5_pt(knext), p5_pt(knext), ip), ip).hi > (double)N_tot) knext = p5_dn1(knext, ip);
        if (knext <= p5_up1(ko * min_step_ratio, ip) && knext < task.ko_target) {
            if (!force_tau && S.ko_last_tau < ko) { force_tau = 1; goto retry_slab; }
            ko = knext;
            slabs++;
            break;
        }
        ko = knext;
        slabs++;
    }
    out.ok = (ko >= task.ko_target && err == 0) ? 1 : 0;
    out.err = err;
    out.slabs = slabs;
    out.ko_reached = ko;
    return out;
}

#endif /* STAGE5_CORE_H */
