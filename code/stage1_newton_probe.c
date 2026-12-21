/* stage1_newton_probe.c
 *
 * Stage 1 : Exact Newton Probe for the Neumann Laplacian
 * on 2D Confocal Elliptic Annuli Omega(mu1, mu2) = {mu1 < mu < mu1 + h}.
 *
 * Computes N_N(Omega; k) = #{j >= 0 : sqrt(lambda_j) <= k} (including lambda_0 = 0)
 * across all 4 Mathieu angular symmetry classes:
 *   fam 0: ce_{2r}(nu, q),   r >= 0 (even-even, includes m=0 radial branch with lambda_{0,0}=0)
 *   fam 1: ce_{2r+1}(nu, q), r >= 0 (even-odd)
 *   fam 2: se_{2r+1}(nu, q), r >= 0 (odd-even)
 *   fam 3: se_{2r+2}(nu, q), r >= 0 (odd-odd)
 *
 * Verification across all 7 x 8 = 56 geometries:
 *   mu1 in {0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0}
 *   h   in {0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0}
 * up to k = 80:
 *   - Phase A (Exact Jump-by-Jump Left-Limit Check): extracts EVERY exact Neumann
 *     eigenfrequency k_{m,n} in [0, k_exact_cap] where k_exact_cap = min(80, sqrt(8*1500/S)),
 *     and evaluates N_N(k_j^-) - W(k_j) at EVERY distinct positive jump k_j^-!
 *     (Covers ALL k in [0, 80] jump-by-jump whenever W(80) <= 1500, and the first ~1,500
 *     exact eigenvalues jump-by-jump on larger-area rings so zero small-k jumps are missed!)
 *   - Phase B (High-k Sweep to k = 80): evaluates exact N_N(Omega; k) on a dense grid from
 *     k_exact_cap up to k = 80.0 across every geometry.
 *   - Bonus check at mu1 = 0.0: tests both the confocal focal-slit domain Omega(0, h)
 *     (M'(0) = 0 on all 4 classes, L = 4 + I(h)) and the unslit filled ellipse E_filled(h)
 *     (ce: M'(0) = 0, se: M(0) = 0, L = I(h)).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>

typedef long double R;

#define PI_L 3.141592653589793238462643383279502884L

/* Perimeter integral I(mu) = int_0^{2pi} sqrt(sinh^2(mu) + sin^2(nu)) dnu */
static R perim_one(R mu)
{
    if (mu <= 0.0L) return 4.0L;
    int N = 4096;
    R s2 = sinhl(mu) * sinhl(mu);
    R h = (0.5L * PI_L) / (R)N;
    R sum = 0.0L;
    for (int j = 0; j < N; j++) {
        R nu = ((R)j + 0.5L) * h;
        R sn = sinl(nu);
        sum += sqrtl(s2 + sn * sn);
    }
    return 4.0L * sum * h;
}

static inline R diag_entry(int fam, int i, R q)
{
    R r = (fam == 0) ? (2.0L * i) :
          (fam == 3) ? (2.0L * (i + 1)) : (2.0L * i + 1.0L);
    R Di = r * r;
    if (i == 0 && fam == 1) Di += q;
    if (i == 0 && fam == 2) Di -= q;
    return Di;
}

/* Sturm count (< x) on window [i0, i1) of Mathieu tridiagonal matrix */
static int sturm_win(int fam, int i0, int i1, R q, R x)
{
    int c = 0;
    R q2 = q * q;
    R d = 0.0L;
    for (int i = i0; i < i1; i++) {
        R Di = diag_entry(fam, i, q);
        if (i == i0) {
            d = Di - x;
        } else {
            R e2 = (fam == 0 && i == 1) ? (2.0L * q2) : q2;
            if (fabsl(d) < 1e-35L) d = (d >= 0.0L ? 1e-35L : -1e-35L);
            d = Di - x - e2 / d;
        }
        if (d < 0.0L) c++;
    }
    return c;
}

/* Exact Mathieu characteristic value a_{fam,j}(q) in long double.
 * Uses exact two-sided tridiagonal continued-fraction fixed point when 4*r_j >= 8*q + 80
 * (contraction factor < 1/64 per level, 19-digit machine precision in 5 iterations),
 * local banded Sturm bisection for intermediate j, and full Sturm bisection for small j. */
static R mathieu_eig(int fam, int j, R q)
{
    R rj = (fam == 0) ? (2.0L * j) :
           (fam == 3) ? (2.0L * (j + 1)) : (2.0L * j + 1.0L);
    if (q == 0.0L) return rj * rj;

    if (4.0L * rj >= 8.0L * q + 80.0L && j >= 20) {
        R q2 = q * q;
        R a = rj * rj + q2 / (2.0L * (rj * rj - 1.0L));
        const int M = 10;
        for (int it = 0; it < 5; it++) {
            R L = 0.0L, Rr = 0.0L;
            for (int m = M; m >= 1; m--) {
                R Dm = diag_entry(fam, j - m, q);
                R e2 = (fam == 0 && (j - m + 1) == 1) ? (2.0L * q2) : q2;
                L = e2 / (Dm - a - L);
            }
            for (int m = M; m >= 1; m--) {
                R Dm = diag_entry(fam, j + m, q);
                R e2 = (fam == 0 && (j + m) == 1) ? (2.0L * q2) : q2;
                Rr = e2 / (Dm - a - Rr);
            }
            a = rj * rj - L - Rr;
        }
        return a;
    }

    R sq = sqrtl(q);
    if (rj > 4.0L * sq + 60.0L && j > 65) {
        int W = 55;
        int i0 = j - W;
        int i1 = j + W + 1;
        int target = j - i0;
        R center = rj * rj;
        R span = 2.0L * q + 16.0L + (q * q) / (rj > 2.0L ? (rj - 1.0L) : 1.0L);
        R lo = center - span, hi = center + span;
        for (int it = 0; it < 64; it++) {
            R mid = 0.5L * (lo + hi);
            if (sturm_win(fam, i0, i1, q, mid) > target) hi = mid;
            else lo = mid;
        }
        return 0.5L * (lo + hi);
    } else {
        int n = j + (int)(2.0L * sq) + 70;
        R lo = -2.0L * q - 4.0L;
        R hi = (rj + 2.0L * sq + 10.0L) * (rj + 2.0L * sq + 10.0L) + 2.0L * q + 4.0L;
        for (int it = 0; it < 68; it++) {
            R mid = 0.5L * (lo + hi);
            if (sturm_win(fam, 0, n, q, mid) > j) hi = mid;
            else lo = mid;
        }
        return 0.5L * (lo + hi);
    }
}

/* Fast exact RK4 segment using hyperbolic step recurrence for cosh(2x) */
static long radial_rk4_segment(R a, R q, R xa, R xb, R *y_io, R *v_io)
{
    if (xb <= xa) return 0;
    R y = *y_io, v = *v_io;
    R vmax = fabsl(2.0L * q * coshl(2.0L * xb) - a);
    R vmin = fabsl(2.0L * q * coshl(2.0L * xa) - a);
    R om = sqrtl(vmax > vmin ? vmax : vmin) + 1.0L;
    long ns = 64 + (long)(24.0L * om * (xb - xa));
    R dx = (xb - xa) / (R)ns;
    R ch = coshl(2.0L * xa), sh = sinhl(2.0L * xa);
    R ch_h = coshl(dx), sh_h = sinhl(dx); /* half-step in x is dx/2 => 2*(dx/2) = dx */
    R q2 = 2.0L * q;
    long z = 0;
    for (long i = 0; i < ns; i++) {
        R ch_m = ch * ch_h + sh * sh_h;
        R sh_m = sh * ch_h + ch * sh_h;
        R ch_e = ch_m * ch_h + sh_m * sh_h;
        R sh_e = sh_m * ch_h + ch_m * sh_h;

        R fa = a - q2 * ch;
        R fm = a - q2 * ch_m;
        R fe = a - q2 * ch_e;

        R k1y = v,                 k1v = fa * y;
        R k2y = v + 0.5L*dx*k1v,   k2v = fm * (y + 0.5L*dx*k1y);
        R k3y = v + 0.5L*dx*k2v,   k3v = fm * (y + 0.5L*dx*k2y);
        R k4y = v + dx*k3v,        k4v = fe * (y + dx*k3y);

        R yn = y + (dx / 6.0L) * (k1y + 2.0L*k2y + 2.0L*k3y + k4y);
        R vn = v + (dx / 6.0L) * (k1v + 2.0L*k2v + 2.0L*k3v + k4v);

        R scale = fabsl(yn) + fabsl(vn) / om;
        if (scale > 1e100L) {
            yn *= 1e-100L;
            vn *= 1e-100L;
            y  *= 1e-100L;
        }

        if (i < ns - 1) {
            if ((y > 0.0L && yn <= 0.0L) || (y < 0.0L && yn >= 0.0L)) z++;
        } else {
            if ((y > 0.0L && yn < 0.0L) || (y < 0.0L && yn > 0.0L)) z++;
        }
        y = yn;
        v = vn;
        ch = ch_e;
        sh = sh_e;
    }
    *y_io = y;
    *v_io = v;
    return z;
}

static long radial_neumann_count_and_phase(R a, R q, R m1, R m2, int dir_left, R *theta_out)
{
    if (q == 0.0L && a == 0.0L && dir_left == 0) {
        if (theta_out) *theta_out = 0.0L;
        return 1;
    }
    R v_end = 2.0L * q * coshl(2.0L * m2) - a;
    if (v_end < 0.0L && !theta_out) return 0;

    /* If m1 lies deep in the classically forbidden region (2q cosh(2x) < a),
     * M>0 and M'>0 strictly on [m1, mu_tp] (0 zeros!), and the decaying mode
     * decays by exp(-2 * int sqrt(a - 2q cosh 2x) dx). Advancing m_start up to where
     * at least 55 e-foldings remain before mu_tp changes M'/M at mu_tp by < exp(-110) < 1e-47! */
    R m_start = m1;
    int use_wkb_start = 0;
    if (q > 0.0L && a > 2.0L * q * coshl(2.0L * m1)) {
        R c_tp = a / (2.0L * q);
        R mu_tp = (c_tp > 1.0L) ? (0.5L * acoshl(c_tp)) : 0.0L;
        if (mu_tp > m2) mu_tp = m2;
        if (mu_tp > m1 + 0.02L) {
            /* On [x, mu_tp - d], a - 2q cosh(2t) >= 2q(cosh(2 mu_tp) - cosh(2(mu_tp - d))) >= 4q sinh(2(mu_tp-d)) d.
             * Simpler exact lower bound on int_ms^{mu_tp} sqrt(a - 2q cosh 2t) dt:
             * for t <= (ms + mu_tp)/2 =: mm, sqrt(a - 2q cosh 2t) >= sqrt(a - 2q cosh 2mm),
             * so action >= ((mu_tp - ms)/2) * sqrt(a - 2q cosh(ms + mu_tp)).
             * Find largest ms in [m1, mu_tp] with this lower bound >= 55.0! */
            R f1 = 0.5L * (mu_tp - m1) * sqrtl(a - 2.0L * q * coshl(m1 + mu_tp));
            if (f1 >= 55.0L) {
                R lo = m1, hi = mu_tp;
                for (int it = 0; it < 30; it++) {
                    R mid = 0.5L * (lo + hi);
                    R fm = 0.5L * (mu_tp - mid) * sqrtl(a - 2.0L * q * coshl(mid + mu_tp));
                    if (fm >= 55.0L) lo = mid;
                    else hi = mid;
                }
                m_start = lo;
                use_wkb_start = 1;
            }
        }
    }

    const R V_CUT = 4.0e4L;
    if (theta_out != NULL || v_end <= V_CUT || (sqrtl(v_end) * (m2 - m_start) <= 450.0L)) {
        R y, v;
        if (use_wkb_start) {
            R kap = sqrtl(a - 2.0L * q * coshl(2.0L * m_start));
            y = 1.0L;
            v = kap;
        } else {
            y = (dir_left == 0) ? 1.0L : 0.0L;
            v = (dir_left == 0) ? 0.0L : 1.0L;
        }
        int nseg = 1 + (int)((m2 - m_start) / 0.20L);
        R ds = (m2 - m_start) / (R)nseg;
        long z = 0;
        for (int s = 0; s < nseg; s++) {
            R xa = m_start + s * ds;
            R xb = (s == nseg - 1) ? m2 : (xa + ds);
            z += radial_rk4_segment(a, q, xa, xb, &y, &v);
        }
        long cnt;
        if (fabsl(y) == 0.0L) {
            cnt = z + 1;
            if (theta_out) *theta_out = ((R)z + 0.5L) * PI_L;
        } else {
            cnt = (y * v <= 0.0L) ? (z + 1) : z;
            if (theta_out) {
                R base = (R)z * PI_L;
                R sgn = (z & 1) ? -1.0L : 1.0L;
                *theta_out = base + atan2l(-sgn * v, sgn * y);
            }
        }
        return cnt;
    }

    /* Fast exact WKB+RK4 hybrid for huge V(mu) > 4e4, with pure-RK4 fallback near integer thresholds */
    R target_c = (a + V_CUT) / (2.0L * q);
    R mu_a = m_start;
    if (target_c > coshl(2.0L * m_start)) {
        mu_a = 0.5L * acoshl(target_c);
        if (mu_a > m2) mu_a = m2;
    }
    R y, v;
    if (use_wkb_start) {
        R kap = sqrtl(a - 2.0L * q * coshl(2.0L * m_start));
        y = 1.0L;
        v = kap;
    } else {
        y = (dir_left == 0) ? 1.0L : 0.0L;
        v = (dir_left == 0) ? 0.0L : 1.0L;
    }
    long z_a = 0;
    if (mu_a > m_start) {
        int nseg = 1 + (int)((mu_a - m_start) / 0.20L);
        R ds = (mu_a - m_start) / (R)nseg;
        for (int s = 0; s < nseg; s++) {
            R xa = m_start + s * ds;
            R xb = (s == nseg - 1) ? mu_a : (xa + ds);
            z_a += radial_rk4_segment(a, q, xa, xb, &y, &v);
        }
    }
    R Va = 2.0L * q * coshl(2.0L * mu_a) - a;
    R sqVa = sqrtl(Va);
    R sgn = (z_a & 1) ? -1.0L : 1.0L;
    R phi_a = (R)z_a * PI_L + atan2l(-sgn * v, sgn * sqVa * y);

    int nq = 128 + (int)(48.0L * (m2 - mu_a));
    if (nq & 1) nq++;
    R hq = (m2 - mu_a) / (R)nq;
    R wkb = 0.0L;
    R ch = coshl(2.0L * mu_a), sh = sinhl(2.0L * mu_a);
    R ch_d = coshl(2.0L * hq), sh_d = sinhl(2.0L * hq);
    for (int i = 0; i <= nq; i++) {
        R V = 2.0L * q * ch - a;
        R w = (i == 0 || i == nq) ? 1.0L : ((i & 1) ? 4.0L : 2.0L);
        wkb += w * sqrtl(V);
        R nch = ch * ch_d + sh * sh_d;
        R nsh = sh * ch_d + ch * sh_d;
        ch = nch; sh = nsh;
    }
    wkb *= hq / 3.0L;

    R V1a = 4.0L * q * sinhl(2.0L * mu_a);
    R V2_end = 2.0L * q * coshl(2.0L * m2) - a;
    R V1b = 4.0L * q * sinhl(2.0L * m2);
    R phi_est = phi_a + wkb;
    phi_est += (V1b / (8.0L * V2_end * sqrtl(V2_end))) * cosl(2.0L * phi_est)
             - (V1a / (8.0L * Va * sqVa)) * cosl(2.0L * phi_a);

    R u = phi_est / PI_L;
    R frac = u - floorl(u);
    if (frac < 3e-3L || frac > 1.0L - 3e-3L) {
        R dummy;
        return radial_neumann_count_and_phase(a, q, m1, m2, dir_left, &dummy);
    }
    if (phi_est < 0.0L) return 0;
    return 1 + (long)floorl(u);
}

static long count_neumann_2d(R k, R m1, R m2, int unslit_filled)
{
    if (k == 0.0L) return 1;
    R q = 0.25L * k * k;
    R amax = 2.0L * q * coshl(2.0L * m2);
    long N = 0;
    for (int fam = 0; fam < 4; fam++) {
        int dir_left = (unslit_filled && m1 == 0.0L && (fam == 2 || fam == 3)) ? 1 : 0;
        for (int j = 0; ; j++) {
            R a = mathieu_eig(fam, j, q);
            if (a > amax) break;
            N += radial_neumann_count_and_phase(a, q, m1, m2, dir_left, NULL);
        }
    }
    return N;
}

/* Find exact eigenfrequency k_{fam, j, n} in [0, k_cap] in 52 bisection steps using count <= n */
static int find_exact_eigenfreq(int fam, int j, int n, R m1, R m2, int unslit_filled, R k_cap, R *k_out)
{
    int dir_left = (unslit_filled && m1 == 0.0L && (fam == 2 || fam == 3)) ? 1 : 0;
    if (fam == 0 && j == 0 && n == 0 && dir_left == 0) {
        *k_out = 0.0L;
        return 1;
    }
    /* Lower bound on k: 2*(k^2/4)*cosh(2*m2) >= a(q) and at q=0, V <= 0 unless k >= r_j / cosh(...) */
    R lo = 0.0L, hi = k_cap;
    for (int it = 0; it < 52; it++) {
        R mid = 0.5L * (lo + hi);
        R qm = 0.25L * mid * mid;
        R am = mathieu_eig(fam, j, qm);
        long cm = radial_neumann_count_and_phase(am, qm, m1, m2, dir_left, NULL);
        if (cm > n) hi = mid;
        else lo = mid;
    }
    *k_out = 0.5L * (lo + hi);
    return 1;
}

static int cmp_R(const void *pa, const void *pb)
{
    R a = *(const R *)pa, b = *(const R *)pb;
    return (a < b) ? -1 : (a > b) ? 1 : 0;
}

typedef struct {
    R mu1, h;
    int unslit;
    long n_exact_eigs;
    R k_exact_cap;
    long n_grid_pts;
    long violations;
    R min_norm_margin;
    R argmin_norm_k;
    long argmin_norm_N;
    R argmin_norm_W;
    R min_raw_diff;
    R argmin_raw_k;
    R k1_first_pos;
} probe_res_t;

static void run_one_geometry(probe_res_t *res)
{
    R m1 = res->mu1, h = res->h, m2 = m1 + h;
    int unslit = res->unslit;
    R S = sinhl(2.0L * m2) - sinhl(2.0L * m1);
    R L = unslit ? perim_one(m2) : (perim_one(m1) + perim_one(m2));
    R cW = S / 8.0L;
    R cL = L / (4.0L * PI_L);

    /* Phase A: Exact jump-by-jump extraction up to W(k_cap) <= 1500 (or k <= 80.0) */
    R k_cap = sqrtl(8.0L * 1500.0L / S);
    if (k_cap > 80.0L) k_cap = 80.0L;
    res->k_exact_cap = k_cap;

    size_t cap_arr = 4096;
    size_t neig = 0;
    R *eigs = (R *)malloc(cap_arr * sizeof(R));

    R q_cap = 0.25L * k_cap * k_cap;
    R amax_cap = 2.0L * q_cap * coshl(2.0L * m2);

    for (int fam = 0; fam < 4; fam++) {
        int dir_left = (unslit && m1 == 0.0L && (fam == 2 || fam == 3)) ? 1 : 0;
        for (int j = 0; ; j++) {
            R a_cap = mathieu_eig(fam, j, q_cap);
            if (a_cap > amax_cap) break;
            long c_cap = radial_neumann_count_and_phase(a_cap, q_cap, m1, m2, dir_left, NULL);
            for (int n = 0; n < (int)c_cap; n++) {
                R kj;
                if (find_exact_eigenfreq(fam, j, n, m1, m2, unslit, k_cap, &kj)) {
                    if (neig >= cap_arr) {
                        cap_arr *= 2;
                        eigs = (R *)realloc(eigs, cap_arr * sizeof(R));
                    }
                    eigs[neig++] = kj;
                }
            }
        }
    }

    qsort(eigs, neig, sizeof(R), cmp_R);
    res->n_exact_eigs = (long)neig;
    res->k1_first_pos = (neig > 1) ? eigs[1] : -1.0L;

    long viol = 0;
    R min_nm = 1e30L, arg_nm_k = 0.0L, arg_nm_W = 0.0L;
    long arg_nm_N = 0;
    R min_raw = 1e30L, arg_raw_k = 0.0L;

    size_t idx = 0;
    while (idx < neig) {
        R kj = eigs[idx];
        size_t next = idx + 1;
        while (next < neig && (eigs[next] - kj) <= 1e-11L * (1.0L + kj)) {
            next++;
        }
        if (kj > 0.0L) {
            long N_left = (long)idx;
            R W_at = cW * kj * kj;
            R diff = (R)N_left - W_at;
            R nm = diff / (cL * kj);
            if (diff < 0.0L) viol++;
            if (diff < min_raw) { min_raw = diff; arg_raw_k = kj; }
            if (nm < min_nm) { min_nm = nm; arg_nm_k = kj; arg_nm_N = N_left; arg_nm_W = W_at; }
        }
        idx = next;
    }

    {
        long N_cap = (long)neig;
        R W_cap = cW * k_cap * k_cap;
        R diff = (R)N_cap - W_cap;
        R nm = diff / (cL * k_cap);
        if (diff < 0.0L) viol++;
        if (diff < min_raw) { min_raw = diff; arg_raw_k = k_cap; }
        if (nm < min_nm) { min_nm = nm; arg_nm_k = k_cap; arg_nm_N = N_cap; arg_nm_W = W_cap; }
    }
    free(eigs);

    /* Phase B: Dense sweep from k_cap up to 80.0 */
    long ngrid = 0;
    if (k_cap < 80.0L) {
        int M_pts = (m2 >= 7.5L) ? 80 : (m2 >= 5.5L) ? 160 : 250;
        for (int p = 1; p <= M_pts; p++) {
            /* Log-spaced from k_cap to 80.0 so both intermediate and k=80 are well sampled */
            R frac = (R)p / (R)M_pts;
            R k = k_cap * powl(80.0L / k_cap, frac);
            if (p == M_pts) k = 80.0L;
            long N_k = count_neumann_2d(k, m1, m2, unslit);
            R W_k = cW * k * k;
            R diff = (R)N_k - W_k;
            R nm = diff / (cL * k);
            ngrid++;
            if (diff < 0.0L) viol++;
            if (diff < min_raw) { min_raw = diff; arg_raw_k = k; }
            if (nm < min_nm) { min_nm = nm; arg_nm_k = k; arg_nm_N = N_k; arg_nm_W = W_k; }
        }
    } else {
        long N80 = count_neumann_2d(80.0L, m1, m2, unslit);
        ngrid = 1;
        if (N80 != res->n_exact_eigs) {
            fprintf(stderr, "WARN mismatch at mu1=%.2Lf h=%.2Lf: exact=%ld count80=%ld\n",
                    m1, h, res->n_exact_eigs, N80);
        }
    }

    res->n_grid_pts = ngrid;
    res->violations = viol;
    res->min_norm_margin = min_nm;
    res->argmin_norm_k = arg_nm_k;
    res->argmin_norm_N = arg_nm_N;
    res->argmin_norm_W = arg_nm_W;
    res->min_raw_diff = min_raw;
    res->argmin_raw_k = arg_raw_k;
}

int main(void)
{
    static const R MU1[7] = {0.0L, 0.05L, 0.2L, 0.5L, 1.0L, 2.0L, 4.0L};
    static const R H_ARR[8] = {0.01L, 0.05L, 0.1L, 0.25L, 0.5L, 1.0L, 2.0L, 4.0L};

    const int NJOBS = 56 + 8;
    probe_res_t jobs[NJOBS];
    int id = 0;
    for (int im = 0; im < 7; im++) {
        for (int ih = 0; ih < 8; ih++) {
            jobs[id].mu1 = MU1[im];
            jobs[id].h = H_ARR[ih];
            jobs[id].unslit = 0;
            id++;
        }
    }
    for (int ih = 0; ih < 8; ih++) {
        jobs[id].mu1 = 0.0L;
        jobs[id].h = H_ARR[ih];
        jobs[id].unslit = 1;
        id++;
    }

    /* Quick self-check of continued-fraction Mathieu solver vs Sturm at q=1600, j=4500 */
    {
        R q_test = 1600.0L;
        for (int fam = 0; fam < 4; fam++) {
            int jt = 4500;
            R a_cf = mathieu_eig(fam, jt, q_test);
            int W = 60;
            R lo = a_cf - 1.0L, hi = a_cf + 1.0L;
            for (int it = 0; it < 70; it++) {
                R mid = 0.5L * (lo + hi);
                if (sturm_win(fam, jt - W, jt + W + 1, q_test, mid) > W) hi = mid;
                else lo = mid;
            }
            R err = fabsl(a_cf - 0.5L * (lo + hi));
            if (err > 1e-9L) {
                fprintf(stderr, "FATAL CF check failed fam=%d err=%Le\n", fam, err);
                return 1;
            }
        }
    }

    double t0 = omp_get_wtime();
    #pragma omp parallel for schedule(dynamic, 1)
    for (int rev = 0; rev < NJOBS; rev++) {
        int j = (rev < 56) ? (55 - rev) : rev;
        run_one_geometry(&jobs[j]);
    }
    double wall = omp_get_wtime() - t0;

    printf("# Stage 1 Newton Probe: Neumann Polya on 2D Confocal Elliptic Annuli (k in [0, 80])\n");
    printf("# Wall time: %.2f s on %d OpenMP threads\n", wall, omp_get_max_threads());
    printf("# Columns: mu1 | h | exact_eigs | k_exact_cap | grid_pts | viol | min_norm_margin | argmin_k | N_left | W_at | min_raw_diff | k1\n");

    long tot_viol_ann = 0, tot_eigs_ann = 0, tot_grid_ann = 0;
    R global_min_nm = 1e30L, global_nm_mu1 = 0, global_nm_h = 0, global_nm_k = 0;
    long global_nm_N = 0;
    R global_nm_W = 0;
    R global_min_raw = 1e30L, global_raw_mu1 = 0, global_raw_h = 0, global_raw_k = 0;

    for (int j = 0; j < 56; j++) {
        probe_res_t *r = &jobs[j];
        printf("ANN  mu1=%4.2Lf h=%4.2Lf | eigs=%5ld kcap=%6.2Lf grid=%3ld | viol=%ld | min_margin=%+.6Lf @ k=%8.4Lf (N=%ld, W=%.4Lf) | min_raw=%+.6Lf @ k=%.4Lf | k1=%.5Lf\n",
               r->mu1, r->h, r->n_exact_eigs, r->k_exact_cap, r->n_grid_pts,
               r->violations, r->min_norm_margin, r->argmin_norm_k,
               r->argmin_norm_N, r->argmin_norm_W,
               r->min_raw_diff, r->argmin_raw_k, r->k1_first_pos);
        tot_viol_ann += r->violations;
        tot_eigs_ann += r->n_exact_eigs;
        tot_grid_ann += r->n_grid_pts;
        if (r->min_norm_margin < global_min_nm) {
            global_min_nm = r->min_norm_margin;
            global_nm_mu1 = r->mu1;
            global_nm_h = r->h;
            global_nm_k = r->argmin_norm_k;
            global_nm_N = r->argmin_norm_N;
            global_nm_W = r->argmin_norm_W;
        }
        if (r->min_raw_diff < global_min_raw) {
            global_min_raw = r->min_raw_diff;
            global_raw_mu1 = r->mu1;
            global_raw_h = r->h;
            global_raw_k = r->argmin_raw_k;
        }
    }

    printf("\n# Summary across ALL 56 Confocal Annuli / Slit-Ellipse Geometries (mu1 in {0..4}, h in {0.01..4}):\n");
    printf("TOTAL_GEOMETRIES = 56\n");
    printf("TOTAL_EXACT_EIGENVALUES_CHECKED = %ld\n", tot_eigs_ann);
    printf("TOTAL_HIGH_K_GRID_EVALS = %ld\n", tot_grid_ann);
    printf("TOTAL_VIOLATIONS = %ld\n", tot_viol_ann);
    printf("GLOBAL_MIN_NORM_MARGIN = %+.9Lf at (mu1=%.2Lf, h=%.2Lf, k=%.6Lf^-, N=%ld, W=%.6Lf)\n",
           global_min_nm, global_nm_mu1, global_nm_h, global_nm_k, global_nm_N, global_nm_W);
    printf("GLOBAL_MIN_RAW_DIFF    = %+.9Lf at (mu1=%.2Lf, h=%.2Lf, k=%.6Lf^-)\n",
           global_min_raw, global_raw_mu1, global_raw_h, global_raw_k);

    printf("\n# Bonus Reference: Unslit Filled Ellipse E_filled(h) (ce: M'(0)=0, se: M(0)=0, L = I(h)):\n");
    long tot_viol_fill = 0;
    for (int j = 56; j < NJOBS; j++) {
        probe_res_t *r = &jobs[j];
        tot_viol_fill += r->violations;
        printf("FILL mu1=0.00 h=%4.2Lf | eigs=%5ld kcap=%6.2Lf grid=%3ld | viol=%ld | min_margin=%+.6Lf @ k=%8.4Lf | min_raw=%+.6Lf @ k=%.4Lf | k1=%.5Lf\n",
               r->h, r->n_exact_eigs, r->k_exact_cap, r->n_grid_pts,
               r->violations, r->min_norm_margin, r->argmin_norm_k,
               r->min_raw_diff, r->argmin_raw_k, r->k1_first_pos);
    }
    printf("FILLED_ELLIPSE_VIOLATIONS = %ld\n", tot_viol_fill);
    return 0;
}
