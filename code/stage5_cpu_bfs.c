/*
 * stage5_cpu_bfs.c
 *
 * Multi-threaded zero-libm, zero-FMA C99 CPU Wavefront BFS Certifier for Stage 5,
 * calling the exact same stage5_core.h kernel as stage5_h100.cu (100% bit-exact
 * GPU == CPU -O0 == CPU -O2).
 *
 * Build:
 *   gcc -std=c99 -D_POSIX_C_SOURCE=200809L -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -Wall -Wextra -Werror -O2 -pthread -o stage5_cpu_bfs stage5_cpu_bfs.c
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <pthread.h>

#include "stage5_core.h"
#include "stage5_host_init.h"

typedef struct {
    int sid;
    p5_box_task_t t;
} work_item_t;

typedef struct {
    const work_item_t *items;
    p5_box_res_t *res;
    size_t n;
    size_t *next_idx;
    pthread_mutex_t *mtx;
    double min_step;
    int max_slabs;
    const p5_consts_t *C;
} worker_arg_t;

static void *worker_fn(void *vp)
{
    worker_arg_t *a = (worker_arg_t *)vp;
    for (;;) {
        size_t i0, i1;
        pthread_mutex_lock(a->mtx);
        i0 = *(a->next_idx);
        i1 = i0 + 16;
        if (i1 > a->n) i1 = a->n;
        *(a->next_idx) = i1;
        pthread_mutex_unlock(a->mtx);
        if (i0 >= a->n) break;
        for (size_t i = i0; i < i1; i++) {
            a->res[i] = p5_run_box_cpu(a->items[i].t, a->min_step, a->max_slabs, a->C);
        }
    }
    return NULL;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <worklist.txt> [n_threads]\n", argv[0]);
        return 2;
    }
    int n_threads = (argc >= 3) ? atoi(argv[2]) : 8;
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 64) n_threads = 64;

    p5_consts_t C;
    int ierr = p5_init_consts(&C);
    if (ierr != 0) { fprintf(stderr, "p5_init_consts failed: %d\n", ierr); return 1; }

    FILE *fp = fopen(argv[1], "r");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", argv[1]); return 2; }

    size_t cap = 4096, n_act = 0;
    work_item_t *active = (work_item_t *)malloc(cap * sizeof(work_item_t));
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
                if (n_act == cap) {
                    cap *= 2;
                    active = (work_item_t *)realloc(active, cap * sizeof(work_item_t));
                }
                active[n_act].sid = sid;
                active[n_act].t.ma = ma; active[n_act].t.mb = mb;
                active[n_act].t.ha = ha; active[n_act].t.hb = hb;
                active[n_act].t.ko_start = kr; active[n_act].t.ko_target = kt;
                n_act++;
                s1_open_area += area;
                if (sid >= 0 && sid < 20) {
                    strip_slabs[sid] += sl;
                    strip_area_open[sid] += area;
                }
            }
        }
    }
    fclose(fp);

    printf("STAGE 5 CPU WAVEFRONT BFS CLOSURE (%d threads)\n", n_threads);
    printf("STAGE 1 INPUT: closed=%lld (area=%.6f) | open=%zu (area=%.6f) | total_area=%.6f\n",
           s1_closed_cells, s1_closed_area, n_act, s1_open_area, s1_closed_area + s1_open_area);
    fflush(stdout);

    long long bfs_closed_cells = 0, bfs_slabs = 0;
    double bfs_closed_area = 0.0;
    int tot_err = 0;
    time_t t0 = time(NULL);
    double ip = C.INF_POS;

    for (int level = 0; level <= 22 && n_act > 0; level++) {
        double min_step = (level < 12) ? 1.0003 : ((level < 17) ? 1.00005 : 1.000001);
        int max_slabs = (level < 12) ? 3000 : ((level < 17) ? 10000 : 30000);

        p5_box_res_t *res = (p5_box_res_t *)malloc(n_act * sizeof(p5_box_res_t));
        size_t next_idx = 0;
        pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
        pthread_t th[64];
        worker_arg_t warg;
        warg.items = active;
        warg.res = res;
        warg.n = n_act;
        warg.next_idx = &next_idx;
        warg.mtx = &mtx;
        warg.min_step = min_step;
        warg.max_slabs = max_slabs;
        warg.C = &C;

        int nt = (n_act < (size_t)n_threads) ? (int)n_act : n_threads;
        for (int t = 0; t < nt; t++) pthread_create(&th[t], NULL, worker_fn, &warg);
        for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);

        size_t ncap = (n_act * 2 > 1024) ? n_act * 2 : 1024;
        work_item_t *next_act = (work_item_t *)malloc(ncap * sizeof(work_item_t));
        size_t n_next = 0;
        long long lvl_closed = 0, lvl_split = 0, lvl_slabs = 0;
        double lvl_closed_area = 0.0, lvl_open_area = 0.0;

        for (size_t i = 0; i < n_act; i++) {
            const work_item_t *wi = &active[i];
            const p5_box_res_t *r = &res[i];
            tot_err |= r->err;
            lvl_slabs += r->slabs;
            bfs_slabs += r->slabs;
            if (wi->sid >= 0 && wi->sid < 20) strip_slabs[wi->sid] += r->slabs;
            double area = (wi->t.mb - wi->t.ma) * (wi->t.hb - wi->t.ha);
            if (r->ok) {
                lvl_closed++;
                bfs_closed_cells++;
                lvl_closed_area += area;
                bfs_closed_area += area;
                if (wi->sid >= 0 && wi->sid < 20) {
                    strip_cells[wi->sid]++;
                    strip_area_closed[wi->sid] += area;
                    strip_area_open[wi->sid] -= area;
                }
            } else if (r->slabs >= max_slabs && r->ko_reached > wi->t.ko_start * 1.08) {
                lvl_open_area += area;
                next_act[n_next] = *wi;
                next_act[n_next].t.ko_start = r->ko_reached;
                n_next++;
            } else {
                lvl_split++;
                lvl_open_area += area;
                int derr = 0;
                double dw_h = p5_W_out_box_hi(wi->t.ma, wi->t.hb, ip, &derr).hi - p5_W_out_box_hi(wi->t.ma, wi->t.ha, ip, &derr).hi;
                double dw_m = p5_W_out_box_hi(wi->t.ma, wi->t.hb, ip, &derr).hi - p5_W_out_box_hi(wi->t.mb, wi->t.hb, ip, &derr).hi;
                tot_err |= derr;
                work_item_t c1 = *wi, c2 = *wi;
                c1.t.ko_start = r->ko_reached;
                c2.t.ko_start = r->ko_reached;
                if (dw_m > dw_h && (wi->t.mb - wi->t.ma) > 1e-6) {
                    double mm = 0.5 * (wi->t.ma + wi->t.mb);
                    c1.t.mb = mm; c2.t.ma = mm;
                } else {
                    double hm = 0.5 * (wi->t.ha + wi->t.hb);
                    c1.t.hb = hm; c2.t.ha = hm;
                }
                next_act[n_next++] = c1;
                next_act[n_next++] = c2;
            }
        }
        printf("  LEVEL %2d | in=%8zu | closed=%8lld (area=%.6f) | split=%8lld -> next=%8zu (open_area=%.6f) | slabs=%10lld | err=%d | elapsed=%lds\n",
               level, n_act, lvl_closed, lvl_closed_area, lvl_split, n_next, lvl_open_area, lvl_slabs, tot_err, (long)(time(NULL) - t0));
        fflush(stdout);

        free(res);
        free(active);
        active = next_act;
        n_act = n_next;
    }

    double rem_area = 0.0;
    for (size_t i = 0; i < n_act; i++)
        rem_area += (active[i].t.mb - active[i].t.ma) * (active[i].t.hb - active[i].t.ha);

    printf("\nPER-STRIP SUMMARY:\n");
    for (int sid = 1; sid <= 13; sid++) {
        if (strip_cells[sid] > 0 || strip_slabs[sid] > 0) {
            printf("  STRIP %2d : closed_cells=%9lld | total_slabs=%12lld | closed_area=%.6f | open_area=%.6f\n",
                   sid, strip_cells[sid], strip_slabs[sid], strip_area_closed[sid], (strip_area_open[sid] > 1e-12 ? strip_area_open[sid] : 0.0));
        }
    }
    printf("\nSTAGE 5 FINAL SUMMARY: total_closed_cells=%lld | total_slabs=%lld | closed_area=%.6f | K_rem=%.6f | remaining_boxes=%zu | err=%d | wall=%lds\n",
           s1_closed_cells + bfs_closed_cells, s1_closed_slabs + bfs_slabs,
           s1_closed_area + bfs_closed_area, rem_area, n_act, tot_err, (long)(time(NULL) - t0));
    printf("OVERALL VERDICT: %s | NFAIL = %d\n", (n_act == 0 && tot_err == 0) ? "PASS" : "INCOMPLETE", tot_err + (n_act == 0 ? 0 : 1));
    free(active);
    return (n_act == 0 && tot_err == 0) ? 0 : 1;
}
