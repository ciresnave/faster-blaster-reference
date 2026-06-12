/* zhqr2 - Hessenberg QR reduction (complex double, variant with 2x2 blocks) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zhqr2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau,
                                     double _Complex *work, int *info) {
    (void)work;
    *info = 0;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < *m) {
        *info = -4;
        return;
    }

    int minmn = (*m < *n) ? *m : *n;
    if (minmn == 0) {
        return;
    }

    for (int k = 0; k < minmn; k++) {
        int rows_below = *m - k;
        if (rows_below > 1) {
            double _Complex alpha = a[k + (k * (*lda))];
            int incv = *lda;
            zlarfg_(&rows_below, &alpha, &a[(k + 1) + (k * (*lda))], &incv, &tau[k]);
            a[k + (k * (*lda))] = alpha;

            if (k + 1 < *n) {
                int cols_right = *n - k - 1;
                char side = 'L';
                char trans = 'N';
                zlarf_(&side, &trans, &rows_below, &cols_right, &a[k + (k * (*lda))], &incv, &tau[k],
                       &a[k + ((k + 1) * (*lda))], lda);
            }
        } else {
            tau[k] = 0.0;
        }
    }
}
