/**
 * @file dgeequ.c
 * @brief Reference implementation of DGEEQU (Double general matrix equilibration)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dgeequ_(int *m, int *n, double *a, int *lda,
    double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    int mm = *m, nn = *n, lda_v = *lda;
    *info = 0;
    if (mm < 0) { *info = -1; return; }
    if (nn < 0) { *info = -2; return; }
    if (mm == 0 || nn == 0) { *amax = 0; return; }
    *amax = 0;
    for (int i = 0; i < mm; i++) r[i] = 0;
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < mm; i++) {
            double val = (double)fabs((double)a[i + j * lda_v]);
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
        for (int i = 0; i < mm; i++) {
            double val = r[i] * (double)fabs((double)a[i + j * lda_v]);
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

/* dgeequ: C alias for Fortran-convention dgeequ_ */
FBR_EXPORT void dgeequ(int *m, int *n, double *a, int *lda,
    double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    dgeequ_(m, n, a, lda, r, c, rowcnd, colcnd, amax, info);
}

