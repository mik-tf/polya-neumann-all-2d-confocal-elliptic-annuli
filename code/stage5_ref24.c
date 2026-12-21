#include <stdio.h>
#include <stdlib.h>
#include "stage5_core.h"
#include "stage5_host_init.h"

int main(void)
{
    p5_consts_t C;
    int ierr = p5_init_consts(&C);
    if (ierr != 0) { fprintf(stderr, "init error %d\n", ierr); return 1; }

    /* 24 representative micro-boxes across ALL 4 edges + center of [0, 0.75] x [0.1505, 4.07] */
    p5_box_task_t tasks[24] = {
        /* Left edge (focal slit mu_1 = 0): thin -> thick */
        {0.000, 0.002, 0.155, 0.157, 150.0,  620.0},
        {0.000, 0.002, 0.300, 0.304, 150.0,  600.0},
        {0.000, 0.001, 0.800, 0.802, 200.0,  800.0},
        {0.000, 0.001, 1.800, 1.802, 200.0,  800.0},
        {0.000, 0.002, 3.000, 3.004, 200.0, 1200.0},
        {0.000, 0.005, 4.000, 4.010, 200.0, 1200.0},
        /* Bottom edge (thin ring h = 0.15..0.70): mu_1 = 0.05..0.60 */
        {0.050, 0.052, 0.155, 0.157, 150.0,  600.0},
        {0.150, 0.152, 0.170, 0.172, 150.0,  600.0},
        {0.250, 0.252, 0.170, 0.172, 150.0,  600.0},
        {0.350, 0.354, 0.230, 0.234, 150.0,  600.0},
        {0.450, 0.454, 0.320, 0.324, 150.0,  600.0},
        {0.550, 0.555, 0.700, 0.705, 150.0,  700.0},
        /* Top edge (staircase ceiling h = 2.60..4.00): mu_1 = 0.08..0.70 */
        {0.080, 0.085, 3.950, 3.960, 200.0, 1200.0},
        {0.200, 0.205, 3.800, 3.810, 200.0, 1200.0},
        {0.300, 0.305, 3.550, 3.560, 200.0, 1200.0},
        {0.400, 0.405, 3.100, 3.110, 200.0, 1200.0},
        {0.550, 0.555, 2.900, 2.910, 200.0, 1200.0},
        {0.680, 0.690, 2.500, 2.510, 200.0, 1200.0},
        /* Right edge + deep interior */
        {0.650, 0.6625, 1.450, 1.4522, 200.0, 2202.5},
        {0.700, 0.710,  2.000, 2.005,  200.0, 1500.0},
        {0.100, 0.102,  1.200, 1.204,  200.0,  900.0},
        {0.220, 0.224,  1.500, 1.504,  200.0, 1000.0},
        {0.380, 0.384,  1.500, 1.504,  200.0, 1000.0},
        {0.520, 0.525,  1.800, 1.805,  200.0, 1200.0},
    };

    printf("STAGE 5 BIT-EXACT 24-BOX CROSS-CHECK\n");
    int tot_err = 0;
    for (int i = 0; i < 24; i++) {
        p5_box_res_t r = p5_run_box_cpu(tasks[i], 1.000001, 5000, &C);
        uint64_t kb;
        memcpy(&kb, &r.ko_reached, 8);
        printf("BOX %2d [%.4f,%.4f]x[%.4f,%.4f] ok=%d err=%d slabs=%4d kr=%.9f hex=%016llx\n",
               i, tasks[i].ma, tasks[i].mb, tasks[i].ha, tasks[i].hb,
               r.ok, r.err, r.slabs, r.ko_reached, (unsigned long long)kb);
        tot_err |= r.err;
    }
    printf("SUMMARY: err=%d\n", tot_err);
    return (tot_err == 0) ? 0 : 1;
}
