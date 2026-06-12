/* dlaruv - Return a vector of random doubles from a uniform (0,1) distribution */
#include <blas_reference.h>

#include "laruv_table.h"

LAPACK_AUX FBR_EXPORT void dlaruv_(int *iseed, int *n, double *x) {
    const double r = 1.0 / (double)FB_LARUV_IPW2;

    if (!iseed || !n || !x || *n < 1) {
        return;
    }

    int i1 = iseed[0];
    int i2 = iseed[1];
    int i3 = iseed[2];
    int i4 = iseed[3];
    int it1 = i1;
    int it2 = i2;
    int it3 = i3;
    int it4 = i4;
    const int count = (*n < FB_LARUV_LV) ? *n : FB_LARUV_LV;

    for (int i = 0; i < count; ++i) {
        for (;;) {
            it4 = i4 * k_fb_laruv_mm[i][3];
            it3 = it4 / FB_LARUV_IPW2;
            it4 -= FB_LARUV_IPW2 * it3;
            it3 += (i3 * k_fb_laruv_mm[i][3]) + (i4 * k_fb_laruv_mm[i][2]);
            it2 = it3 / FB_LARUV_IPW2;
            it3 -= FB_LARUV_IPW2 * it2;
            it2 += (i2 * k_fb_laruv_mm[i][3]) + (i3 * k_fb_laruv_mm[i][2]) + (i4 * k_fb_laruv_mm[i][1]);
            it1 = it2 / FB_LARUV_IPW2;
            it2 -= FB_LARUV_IPW2 * it1;
            it1 += (i1 * k_fb_laruv_mm[i][3]) + (i2 * k_fb_laruv_mm[i][2]) + (i3 * k_fb_laruv_mm[i][1]) +
                   (i4 * k_fb_laruv_mm[i][0]);
            it1 %= FB_LARUV_IPW2;

            x[i] = r * ((double)it1 + r * ((double)it2 + r * ((double)it3 + r * (double)it4)));
            if (x[i] != 1.0) {
                break;
            }

            i1 += 2;
            i2 += 2;
            i3 += 2;
            i4 += 2;
        }
    }

    iseed[0] = it1;
    iseed[1] = it2;
    iseed[2] = it3;
    iseed[3] = it4;
}
