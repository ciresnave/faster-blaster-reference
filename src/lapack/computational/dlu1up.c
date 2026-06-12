/* dlu1up - Rank-1 update of LU factorization (double precision) */
#include <blas_reference.h>

#include <float.h>

LAPACK_KERNEL FBR_EXPORT void dlu1up_(int *m, int *n, double *lu, int *ldu, double *y, int *k, int *info) {
    int mm;
    int nn;
    int ldu_val;
    int kk;
    int minmn;

    if (info == NULL) {
        return;
    }
    if (m == NULL || n == NULL || lu == NULL || ldu == NULL || y == NULL || k == NULL) {
        *info = -1;
        return;
    }

    *info = 0;
    mm = *m;
    nn = *n;
    ldu_val = *ldu;
    kk = *k;

    if (mm <= 0 || nn <= 0 || kk < 0 || kk >= nn || ldu_val < 1) {
        *info = -1;
        return;
    }

    minmn = (mm < nn) ? mm : nn;

    for (int i = 0; i < minmn && i < kk; ++i) {
        const double pivot = lu[i + (i * ldu_val)];
        if (fabs(pivot) > DBL_EPSILON) {
            const double factor = y[i] / pivot;
            for (int row = i + 1; row < mm; ++row) {
                y[row] += factor * lu[row + (i * ldu_val)];
            }
        }
    }

    for (int j = kk; j < nn; ++j) {
        if (j < minmn) {
            const double pivot = lu[j + (j * ldu_val)];
            if (fabs(pivot) > DBL_EPSILON) {
                lu[kk + (j * ldu_val)] += y[j] / pivot;
            }
        }
    }
}
