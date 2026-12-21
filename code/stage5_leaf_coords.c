/* Exact Stage 5 leaf coordinates from a quadtree id sNN_mMM_hHH[_qDDD].
 * Root cell arithmetic is copied from the --cell branch of stage5_final_closure_cert.c;
 * each quadtree digit d halves the box at 0.5 * (a + b), with bit 0 of d selecting the upper
 * mu_1 half and bit 1 selecting the upper h half. Prints the four doubles with %.17g, which
 * round-trips exactly through atof. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct { int sid; double ma, mb, ha, hb; int nm, nh; } strip_t;
static const strip_t S[13] = {
    { 1, 0.000, 0.075, 0.150, 1.200, 8, 32}, { 2, 0.000, 0.075, 1.200, 4.070, 6, 32},
    { 3, 0.075, 0.150, 0.150, 1.200, 8, 32}, { 4, 0.075, 0.150, 1.200, 4.000, 6, 32},
    { 5, 0.150, 0.250, 0.164, 1.200, 8, 32}, { 6, 0.150, 0.250, 1.200, 3.950, 6, 32},
    { 7, 0.250, 0.350, 0.164, 1.200, 8, 32}, { 8, 0.250, 0.350, 1.200, 3.650, 6, 32},
    { 9, 0.350, 0.425, 0.224, 3.200, 6, 32}, {10, 0.425, 0.500, 0.307, 3.200, 6, 32},
    {11, 0.500, 0.550, 0.589, 3.000, 4, 24}, {12, 0.550, 0.650, 0.699, 3.000, 6, 24},
    {13, 0.650, 0.750, 1.449, 2.600, 6, 16},
};
int main(int argc, char **argv)
{
    int sid, im, ih, n = 0;
    if (argc != 2 || sscanf(argv[1], "s%d_m%d_h%d%n", &sid, &im, &ih, &n) != 3 || sid < 1 || sid > 13) {
        fprintf(stderr, "usage: %s sNN_mMM_hHH[_qDDD]\n", argv[0]);
        return 2;
    }
    const strip_t *st = &S[sid - 1];
    if (im < 0 || im >= st->nm || ih < 0 || ih >= st->nh) { fprintf(stderr, "bad cell\n"); return 2; }
    double a = st->ma + ((st->mb - st->ma) * (double)im) / (double)st->nm;
    double b = (im == st->nm - 1) ? st->mb : (st->ma + ((st->mb - st->ma) * (double)(im + 1)) / (double)st->nm);
    double h0 = st->ha + ((st->hb - st->ha) * (double)ih) / (double)st->nh;
    double h1 = (ih == st->nh - 1) ? st->hb : (st->ha + ((st->hb - st->ha) * (double)(ih + 1)) / (double)st->nh);
    const char *q = argv[1] + n;
    if (*q != '\0') {
        if (strncmp(q, "_q", 2) != 0) { fprintf(stderr, "bad quadtree suffix\n"); return 2; }
        for (q += 2; *q; q++) {
            if (*q < '0' || *q > '3') { fprintf(stderr, "bad digit\n"); return 2; }
            int d = *q - '0';
            double mm = 0.5 * (a + b), hm = 0.5 * (h0 + h1);
            if (d & 1) a = mm; else b = mm;
            if (d & 2) h0 = hm; else h1 = hm;
        }
    }
    printf("%.17g %.17g %.17g %.17g\n", a, b, h0, h1);
    return 0;
}
