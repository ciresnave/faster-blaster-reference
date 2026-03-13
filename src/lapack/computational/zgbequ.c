/**
 * @file zgbequ.c
 * @brief Reference implementation of ZGBEQU (Complex double general band equilibration)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void zgbequ_(int *m, int *n, int *kl, int *ku,
    double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    int mm = *m, nn = *n, kl_v = *kl, ku_v = *ku, ldab_v = *ldab;
    *info = 0;
    if (mm <= 0 || nn <= 0) { *info = -1; return; }
    *amax = 0;
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {
            double val = (double)cabs(ab[(ku_v + i - j) + j * ldab_v]);
            if (val > r[i]) r[i] = val;
            if (val > *amax) *amax = val;
        }
    }
    for (int i = 0; i < mm; i++) {
        if (r[i] == 0) { *info = i + 1; return; }
        r[i] = (double)1 / r[i];
    }
    for (int j = 0; j < nn; j++) c[j] = 0;
    for (int j = 0; j < nn; j++) {
        int i1 = (j - ku_v > 0) ? j - ku_v : 0;
        int i2 = (j + kl_v < mm - 1) ? j + kl_v : mm - 1;
        for (int i = i1; i <= i2; i++) {
            double val = r[i] * (double)cabs(ab[(ku_v + i - j) + j * ldab_v]);
            if (val > c[j]) c[j] = val;
        }
        if (c[j] == 0) { *info = mm + j + 1; return; }
        c[j] = (double)1 / c[j];
    }
    double rmin = r[0], rmax = r[0];
    for (int i = 1; i < mm; i++) {
        if (r[i] < rmin) rmin = r[i];
        if (r[i] > rmax) rmax = r[i];
    }
    *rowcnd = rmin / rmax;
    double cmin = c[0], cmax = c[0];
    for (int j = 1; j < nn; j++) {
        if (c[j] < cmin) cmin = c[j];
        if (c[j] > cmax) cmax = c[j];
    }
    *colcnd = cmin / cmax;
}


/* zgbequ: C alias for Fortran-convention zgbequ_ */
FBR_EXPORT void zgbequ(int *m, int *n, int *kl, int *ku,
    double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    zgbequ_(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info);
}

