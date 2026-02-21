/**
 * @file dspr.c
 * @brief DSPR - Double Symmetric Packed Rank-1 Update
 * A := alpha*x*x**T + A where A is symmetric stored in packed format
 */

#include <blas_reference.h>

/**
 * Double precision symmetric packed rank-1 update
 */
__attribute__((noinline)) void dspr_ref(char uplo, int n, double alpha, const double *x, int incx, double *ap) {
    if (n <= 0 || alpha == 0.0)
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int kx = (incx > 0) ? 0 : (n - 1) * (-incx);
    int ix = kx;

    if (upper) {
        // Upper packed storage
        int kk = 0;
        for (int j = 0; j < n; j++) {
            double temp = alpha * x[ix];
            int k = kk;
            for (int i = 0; i <= j; i++) {
                ap[k] += x[kx + (i * incx)] * temp;
                k++;
            }
            kk += (j + 1);
            ix += incx;
        }
    } else {
        // Lower packed storage
        int kk = 0;
        for (int j = 0; j < n; j++) {
            double temp = alpha * x[ix];
            int k = kk;
            for (int i = j; i < n; i++) {
                ap[k] += x[kx + (i * incx)] * temp;
                k++;
            }
            kk += (n - j);
            ix += incx;
        }
    }
}

/**
 * Double precision symmetric packed rank-1 update (Fortran wrapper)
 */
void dspr_(const char *uplo, const int *n, const double *alpha, const double *x, const int *incx, double *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !ap)
        return;
    dspr_ref(*uplo, *n, *alpha, x, *incx, ap);
}

