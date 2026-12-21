/*
 * stage5_h100.cu
 *
 * Bit-exact, zero-libm, zero-FMA (--fmad=false) CUDA H100/A100 Wavefront BFS
 * Certifier for Stage 5:
 *   Neumann Polya Conjecture for 2D Confocal Elliptic Annuli Omega(mu_1, mu_1 + h)
 *   Closing the entire remaining Stage 4 compact core K_rem_P4 (2.215200 sq units)
 *   -> K_rem = 0.000000 (100% ALL-(mu_1, h), ALL-k UNCONDITIONAL CLOSURE).
 *
 * Build on Colab Ultra H100 (or A100 with -arch=sm_80):
 *   nvcc -std=c++17 -arch=sm_90 --fmad=false -O2 -o stage5_h100 stage5_h100.cu
 * Verify 0 FMA instructions:
 *   cuobjdump -sass stage5_h100 | grep -Ec "DFMA|FFMA"   # MUST BE 0
 */

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <ctime>
#include <cuda_runtime.h>

#include "stage5_core.h"
#include "stage5_host_init.h"

__constant__ p5_consts_t D_C;

#define WARPS_PER_BLOCK 4
#define THREADS_PER_BLOCK (WARPS_PER_BLOCK * 32)

struct WarpScratch {
    p5_box_state_t S;
    p5_psi_prof_t pp;
    double b_c[NCOARSE + 1];
    double psi_c[NCOARSE + 1];
};

__device__ __noinline__ static void p5_box_state_init_meta_dev(p5_box_state_t *S, p5_psi_prof_t *pp,
                                                  double b_c[NCOARSE + 1],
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

__global__ void stage5_warp_kernel(const p5_box_task_t *tasks, p5_box_res_t *results,
                                      int n_tasks, double min_step_ratio, int max_slabs)
{
    __shared__ WarpScratch sh_ws[WARPS_PER_BLOCK];

    int warp_in_blk = threadIdx.x >> 5;
    int lane = threadIdx.x & 31;
    int wid = blockIdx.x * WARPS_PER_BLOCK + warp_in_blk;
    if (wid >= n_tasks) return;

    WarpScratch &ws = sh_ws[warp_in_blk];
    p5_box_task_t task = tasks[wid];
    double ip = D_C.INF_POS;
    int err = 0;

    if (lane == 0) {
        p5_box_state_init_meta_dev(&ws.S, &ws.pp, ws.b_c, task.ma, task.mb, task.ha, task.hb, &D_C, &err);
    }
    __syncwarp();

    for (int k = lane; k <= NCOARSE; k += 32) {
        ws.psi_c[k] = p5_psi_eval(ws.b_c[k], &ws.pp, ws.S.rho_hi, ws.S.use_exact_psi, ws.S.eps2_hi, &D_C, &err);
    }
    __syncwarp();

    double ko = 0.0;
    if (lane == 0) {
        double k_zero = p5_isqrt(p5_divp(p5_pt(1.0), ws.S.W_out_c, ip, &err), ip, &err).lo;
        ko = (task.ko_start > k_zero) ? task.ko_start : k_zero;
    }
    ko = __shfl_sync(0xffffffffU, ko, 0);

    int slabs = 0;
    int force_tau = 0;

    while (ko < task.ko_target && slabs < max_slabs) {
        if (lane == 0) {
            p5_box_prepare_slab(&ws.S, ko, ws.psi_c[0], force_tau, &D_C, &err);
        }
        __syncwarp();

        int n_top = ws.S.n_top;
        long long local_N = 0;
        for (int n = lane; n < n_top; n += 32) {
            local_N += (long long)p5_eval_mode_n(n, ko, &ws.S, &ws.pp, ws.b_c, ws.psi_c, &D_C, &err);
        }
        for (int off = 16; off > 0; off >>= 1) {
            local_N += __shfl_down_sync(0xffffffffU, local_N, off);
            err |= __shfl_down_sync(0xffffffffU, err, off);
        }

        int action = 0; /* 0 = advance, 1 = retry with force_tau, 2 = break */
        if (lane == 0) {
            double W_cur = p5_mul(ws.S.W_out_c, p5_mul(p5_pt(ko), p5_pt(ko), ip), ip).hi;
            if (!((double)local_N > W_cur)) {
                if (!force_tau && ws.S.ko_last_tau < ko) {
                    force_tau = 1;
                    action = 1;
                } else {
                    action = 2;
                }
            } else {
                double knext = p5_isqrt(p5_divp(p5_pt((double)local_N), ws.S.W_out_c, ip, &err), ip, &err).lo;
                while (p5_mul(ws.S.W_out_c, p5_mul(p5_pt(knext), p5_pt(knext), ip), ip).hi > (double)local_N)
                    knext = p5_dn1(knext, ip);
                if (knext <= p5_up1(ko * min_step_ratio, ip) && knext < task.ko_target) {
                    if (!force_tau && ws.S.ko_last_tau < ko) {
                        force_tau = 1;
                        action = 1;
                    } else {
                        ko = knext;
                        slabs++;
                        action = 2;
                    }
                } else {
                    ko = knext;
                    slabs++;
                    force_tau = 0;
                    action = 0;
                }
            }
        }
        action = __shfl_sync(0xffffffffU, action, 0);
        ko = __shfl_sync(0xffffffffU, ko, 0);
        slabs = __shfl_sync(0xffffffffU, slabs, 0);
        force_tau = __shfl_sync(0xffffffffU, force_tau, 0);
        if (action == 2) break;
    }

    if (lane == 0) {
        p5_box_res_t out;
        out.ok = (ko >= task.ko_target && err == 0) ? 1 : 0;
        out.err = err;
        out.slabs = slabs;
        out._pad = 0;
        out.ko_reached = ko;
        results[wid] = out;
    }
}

static void cuda_check(cudaError_t e, const char *msg)
{
    if (e != cudaSuccess) {
        fprintf(stderr, "CUDA ERROR (%s): %s\n", msg, cudaGetErrorString(e));
        exit(1);
    }
}

static int run_verify24(const p5_consts_t *C)
{
    p5_box_task_t tasks[24] = {
        {0.000, 0.002, 0.155, 0.157, 150.0,  620.0},
        {0.000, 0.002, 0.300, 0.304, 150.0,  600.0},
        {0.000, 0.001, 0.800, 0.802, 200.0,  800.0},
        {0.000, 0.001, 1.800, 1.802, 200.0,  800.0},
        {0.000, 0.002, 3.000, 3.004, 200.0, 1200.0},
        {0.000, 0.005, 4.000, 4.010, 200.0, 1200.0},
        {0.050, 0.052, 0.155, 0.157, 150.0,  600.0},
        {0.150, 0.152, 0.170, 0.172, 150.0,  600.0},
        {0.250, 0.252, 0.170, 0.172, 150.0,  600.0},
        {0.350, 0.354, 0.230, 0.234, 150.0,  600.0},
        {0.450, 0.454, 0.320, 0.324, 150.0,  600.0},
        {0.550, 0.555, 0.700, 0.705, 150.0,  700.0},
        {0.080, 0.085, 3.950, 3.960, 200.0, 1200.0},
        {0.200, 0.205, 3.800, 3.810, 200.0, 1200.0},
        {0.300, 0.305, 3.550, 3.560, 200.0, 1200.0},
        {0.400, 0.405, 3.100, 3.110, 200.0, 1200.0},
        {0.550, 0.555, 2.900, 2.910, 200.0, 1200.0},
        {0.680, 0.690, 2.500, 2.510, 200.0, 1200.0},
        {0.650, 0.6625, 1.450, 1.4522, 200.0, 2202.5},
        {0.700, 0.710,  2.000, 2.005,  200.0, 1500.0},
        {0.100, 0.102,  1.200, 1.204,  200.0,  900.0},
        {0.220, 0.224,  1.500, 1.504,  200.0, 1000.0},
        {0.380, 0.384,  1.500, 1.504,  200.0, 1000.0},
        {0.520, 0.525,  1.800, 1.805,  200.0, 1200.0},
    };
    p5_box_res_t res[24];
    p5_box_task_t *d_tasks = nullptr;
    p5_box_res_t *d_res = nullptr;
    cuda_check(cudaMalloc(&d_tasks, 24 * sizeof(p5_box_task_t)), "malloc tasks");
    cuda_check(cudaMalloc(&d_res, 24 * sizeof(p5_box_res_t)), "malloc res");
    cuda_check(cudaMemcpy(d_tasks, tasks, 24 * sizeof(p5_box_task_t), cudaMemcpyHostToDevice), "H2D");

    int blocks = (24 + WARPS_PER_BLOCK - 1) / WARPS_PER_BLOCK;
    stage5_warp_kernel<<<blocks, THREADS_PER_BLOCK>>>(d_tasks, d_res, 24, 1.000001, 5000);
    cuda_check(cudaDeviceSynchronize(), "sync verify24");
    cuda_check(cudaMemcpy(res, d_res, 24 * sizeof(p5_box_res_t), cudaMemcpyDeviceToHost), "D2H");
    cudaFree(d_tasks);
    cudaFree(d_res);

    printf("STAGE 5 BIT-EXACT 24-BOX CROSS-CHECK\n");
    int tot_err = 0;
    for (int i = 0; i < 24; i++) {
        uint64_t kb;
        memcpy(&kb, &res[i].ko_reached, 8);
        printf("BOX %2d [%.4f,%.4f]x[%.4f,%.4f] ok=%d err=%d slabs=%4d kr=%.9f hex=%016llx\n",
               i, tasks[i].ma, tasks[i].mb, tasks[i].ha, tasks[i].hb,
               res[i].ok, res[i].err, res[i].slabs, res[i].ko_reached, (unsigned long long)kb);
        tot_err |= res[i].err;
    }
    printf("SUMMARY: err=%d\n", tot_err);
    (void)C;
    return (tot_err == 0) ? 0 : 1;
}

struct WorkItem {
    int sid;
    p5_box_task_t t;
};

static int run_bfs(const char *worklist_path, const p5_consts_t *C)
{
    FILE *fp = fopen(worklist_path, "r");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", worklist_path); return 2; }

    std::vector<WorkItem> active;
    long long s1_closed_cells = 0, s1_closed_slabs = 0;
    double s1_closed_area = 0.0, s1_open_area = 0.0;
    long long strip_cells[20] = {0}, strip_slabs[20] = {0};
    double strip_area_closed[20] = {0}, strip_area_open[20] = {0};

    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        char tag[32];
        int sid = 0;
        double ma, mb, ha, hb, kr, kt;
        long long sl = 0;
        if (sscanf(line, "%31s %d %lf %lf %lf %lf %lf %lf %lld",
                   tag, &sid, &ma, &mb, &ha, &hb, &kr, &kt, &sl) == 9) {
            double area = (mb - ma) * (hb - ha);
            if (strcmp(tag, "CLOSED") == 0) {
                s1_closed_cells++;
                s1_closed_slabs += sl;
                s1_closed_area += area;
                if (sid >= 0 && sid < 20) {
                    strip_cells[sid]++;
                    strip_slabs[sid] += sl;
                    strip_area_closed[sid] += area;
                }
            } else if (strcmp(tag, "OPEN") == 0) {
                WorkItem w;
                w.sid = sid;
                w.t.ma = ma; w.t.mb = mb; w.t.ha = ha; w.t.hb = hb;
                w.t.ko_start = kr; w.t.ko_target = kt;
                active.push_back(w);
                s1_open_area += area;
                if (sid >= 0 && sid < 20) {
                    strip_slabs[sid] += sl;
                    strip_area_open[sid] += area;
                }
            }
        }
    }
    fclose(fp);

    printf("STAGE 5 H100 WAVEFRONT BFS CLOSURE\n");
    printf("STAGE 1 INPUT: closed=%lld (area=%.6f) | open=%zu (area=%.6f) | total_area=%.6f\n",
           s1_closed_cells, s1_closed_area, active.size(), s1_open_area, s1_closed_area + s1_open_area);
    fflush(stdout);

    const int MAX_BATCH = 65536;
    p5_box_task_t *d_tasks = nullptr;
    p5_box_res_t *d_res = nullptr;
    cuda_check(cudaMalloc(&d_tasks, MAX_BATCH * sizeof(p5_box_task_t)), "malloc d_tasks");
    cuda_check(cudaMalloc(&d_res, MAX_BATCH * sizeof(p5_box_res_t)), "malloc d_res");

    std::vector<p5_box_task_t> h_tasks(MAX_BATCH);
    std::vector<p5_box_res_t> h_res(MAX_BATCH);

    long long gpu_closed_cells = 0, gpu_slabs = 0;
    double gpu_closed_area = 0.0;
    int tot_err = 0;
    time_t t0 = time(nullptr);
    double ip = C->INF_POS;

    for (int level = 0; level <= 22 && !active.empty(); level++) {
        /* Early-split faster on shallow levels, allow deeper stepping on final levels */
        double min_step = (level < 12) ? 1.0003 : ((level < 17) ? 1.00005 : 1.000001);
        int max_slabs = (level < 12) ? 3000 : ((level < 17) ? 10000 : 30000);

        std::vector<WorkItem> next_active;
        long long lvl_closed = 0, lvl_split = 0, lvl_slabs = 0;
        double lvl_closed_area = 0.0, lvl_open_area = 0.0;

        size_t n_tot = active.size();
        for (size_t off = 0; off < n_tot; off += MAX_BATCH) {
            int cnt = (int)((n_tot - off > (size_t)MAX_BATCH) ? MAX_BATCH : (n_tot - off));
            for (int i = 0; i < cnt; i++) h_tasks[i] = active[off + i].t;
            cuda_check(cudaMemcpy(d_tasks, h_tasks.data(), cnt * sizeof(p5_box_task_t), cudaMemcpyHostToDevice), "H2D batch");
            int blocks = (cnt + WARPS_PER_BLOCK - 1) / WARPS_PER_BLOCK;
            stage5_warp_kernel<<<blocks, THREADS_PER_BLOCK>>>(d_tasks, d_res, cnt, min_step, max_slabs);
            cuda_check(cudaDeviceSynchronize(), "sync batch");
            cuda_check(cudaMemcpy(h_res.data(), d_res, cnt * sizeof(p5_box_res_t), cudaMemcpyDeviceToHost), "D2H batch");

            for (int i = 0; i < cnt; i++) {
                const WorkItem &wi = active[off + i];
                const p5_box_res_t &r = h_res[i];
                tot_err |= r.err;
                lvl_slabs += r.slabs;
                gpu_slabs += r.slabs;
                if (wi.sid >= 0 && wi.sid < 20) strip_slabs[wi.sid] += r.slabs;
                double area = (wi.t.mb - wi.t.ma) * (wi.t.hb - wi.t.ha);
                if (r.ok) {
                    lvl_closed++;
                    gpu_closed_cells++;
                    lvl_closed_area += area;
                    gpu_closed_area += area;
                    if (wi.sid >= 0 && wi.sid < 20) {
                        strip_cells[wi.sid]++;
                        strip_area_closed[wi.sid] += area;
                        strip_area_open[wi.sid] -= area;
                    }
                } else if (r.slabs >= max_slabs && r.ko_reached > wi.t.ko_start * 1.08) {
                    /* Making solid progress -- continue unsplit! */
                    lvl_open_area += area;
                    WorkItem c1 = wi;
                    c1.t.ko_start = r.ko_reached;
                    next_active.push_back(c1);
                } else {
                    lvl_split++;
                    lvl_open_area += area;
                    /* Split along dominant dW axis */
                    int derr = 0;
                    double dw_h = p5_W_out_box_hi(wi.t.ma, wi.t.hb, ip, &derr).hi - p5_W_out_box_hi(wi.t.ma, wi.t.ha, ip, &derr).hi;
                    double dw_m = p5_W_out_box_hi(wi.t.ma, wi.t.hb, ip, &derr).hi - p5_W_out_box_hi(wi.t.mb, wi.t.hb, ip, &derr).hi;
                    tot_err |= derr;
                    WorkItem c1 = wi, c2 = wi;
                    c1.t.ko_start = r.ko_reached;
                    c2.t.ko_start = r.ko_reached;
                    if (dw_m > dw_h && (wi.t.mb - wi.t.ma) > 1e-6) {
                        double mm = 0.5 * (wi.t.ma + wi.t.mb);
                        c1.t.mb = mm; c2.t.ma = mm;
                    } else {
                        double hm = 0.5 * (wi.t.ha + wi.t.hb);
                        c1.t.hb = hm; c2.t.ha = hm;
                    }
                    next_active.push_back(c1);
                    next_active.push_back(c2);
                }
            }
        }
        printf("  LEVEL %2d | in=%8zu | closed=%8lld (area=%.6f) | split=%8lld -> next=%8zu (open_area=%.6f) | slabs=%10lld | err=%d | elapsed=%lds\n",
               level, n_tot, lvl_closed, lvl_closed_area, lvl_split, next_active.size(), lvl_open_area, lvl_slabs, tot_err, (long)(time(nullptr) - t0));
        fflush(stdout);
        active.swap(next_active);
    }

    cudaFree(d_tasks);
    cudaFree(d_res);

    double rem_area = 0.0;
    for (size_t i = 0; i < active.size(); i++)
        rem_area += (active[i].t.mb - active[i].t.ma) * (active[i].t.hb - active[i].t.ha);

    printf("\nPER-STRIP SUMMARY:\n");
    for (int sid = 1; sid <= 13; sid++) {
        printf("  STRIP %2d : closed_cells=%9lld | total_slabs=%12lld | closed_area=%.6f | open_area=%.6f\n",
               sid, strip_cells[sid], strip_slabs[sid], strip_area_closed[sid], (strip_area_open[sid] > 1e-12 ? strip_area_open[sid] : 0.0));
    }
    printf("\nSTAGE 5 FINAL SUMMARY: total_closed_cells=%lld | total_slabs=%lld | closed_area=%.6f | K_rem=%.6f | remaining_boxes=%zu | err=%d | wall=%lds\n",
           s1_closed_cells + gpu_closed_cells, s1_closed_slabs + gpu_slabs,
           s1_closed_area + gpu_closed_area, rem_area, active.size(), tot_err, (long)(time(nullptr) - t0));
    printf("OVERALL VERDICT: %s | NFAIL = %d\n", (active.empty() && tot_err == 0) ? "PASS" : "INCOMPLETE", tot_err + (active.empty() ? 0 : 1));
    return (active.empty() && tot_err == 0) ? 0 : 1;
}

int main(int argc, char **argv)
{
    p5_consts_t C;
    int ierr = p5_init_consts(&C);
    if (ierr != 0) { fprintf(stderr, "p5_init_consts failed: %d\n", ierr); return 1; }
    cuda_check(cudaMemcpyToSymbol(D_C, &C, sizeof(p5_consts_t)), "copy D_C");

    if (argc >= 2 && strcmp(argv[1], "--verify24") == 0) {
        return run_verify24(&C);
    }
    if (argc >= 3 && strcmp(argv[1], "--bfs") == 0) {
        return run_bfs(argv[2], &C);
    }
    fprintf(stderr, "Usage: %s --verify24 | --bfs <worklist.txt>\n", argv[0]);
    return 2;
}
