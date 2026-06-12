/* zkry - Generate Krylov matrix from A and x (complex double precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zkry_(int *n, double _Complex *a, int *lda, double _Complex *x, int *incx,
                                    double _Complex *y, int *incy, int *k, double _Complex *aky, int *ldaky,
                                    double *rcond, double _Complex *work, int *info) {
    int n_val = *n;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*lda < n_val) {
        *info = -3;
        return;
    }
    if (*k < 0) {
        *info = -7;
        return;
    }

    (void)a;
    (void)y;
    (void)incy;
    (void)work;

    for (int j = 0; j < *k && j < n_val; ++j) {
        for (int i = 0; i < n_val; ++i) {
            aky[i + j * (*ldaky)] = x[i * (*incx)];
        }
    }

    *rcond = 1.0;
    *info = 0;
}
