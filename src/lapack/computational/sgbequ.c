/**
 * @file sgbequ.c
 * @brief Reference implementation of SGBEQU (Single general band equilibration)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void sgbequ_(int *m, int *n, int *kl, int *ku,
    float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    int mm = *m, nn = *n, kl_v = *kl, ku_v = *ku, ldab_v = *ldab;
    int min_ldab = kl_v + ku_v + 1;
    *info = 0;
    if (mm < 0) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (kl_v < 0) {
        *info = -3;
        return;
    }
    if (ku_v < 0) {
        *info = -4;
        return;
    }
    if (ldab_v < min_ldab) {
        *info = -6;
        return;
    }
    if (mm == 0 || nn == 0) {
        *rowcnd = 1.0F;
        *colcnd = 1.0F;
        *amax = 0.0F;
        return;
    }

    *amax = 0;
    /* Compute row norms */
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {
            /* band storage: ab[ku+i-j + j*ldab] */
            float val = (float)fabs((double)ab[(ku_v + i - j) + j * ldab_v]);
            if (val > r[i]) r[i] = val;
            if (val > *amax) *amax = val;
        }
    }
    for (int i = 0; i < mm; i++) {
        if (r[i] == 0) { *info = i + 1; return; }
        r[i] = (float)1 / r[i];
    }
    /* Compute col norms after row scaling */
    for (int j = 0; j < nn; j++) c[j] = 0;
    for (int j = 0; j < nn; j++) {
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {
            float val = r[i] * (float)fabs((double)ab[(ku_v + i - j) + j * ldab_v]);
            if (val > c[j]) c[j] = val;
        }
        if (c[j] == 0) { *info = mm + j + 1; return; }
        c[j] = (float)1 / c[j];
    }
    /* Compute rowcnd and colcnd */
    float rmin = r[0], rmax = r[0];
    for (int i = 1; i < mm; i++) {
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }
    *rowcnd = rmin / rmax;
    float cmin = c[0], cmax = c[0];
    for (int j = 1; j < nn; j++) {
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }
    *colcnd = cmin / cmax;
}

