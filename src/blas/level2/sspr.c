/**
 * @file sspr.c
 * @brief SSPR - Single Symmetric Packed Rank-1 Update
 * A := alpha*x*x**T + A where A is symmetric stored in packed format
 */

#include <blas_reference.h>

/**
 * Single precision symmetric packed rank-1 update
 *
 * @param uplo 'U' for upper, 'L' for lower
 * @param n Dimension of A
 * @param alpha Scalar multiplier
 * @param x Input vector (n elements)
 * @param incx Stride for x
 * @param ap Packed storage matrix, modified in-place
 */
__attribute__((noinline)) void sspr_ref(char uplo, int n, float alpha, const float *x, int incx, float *ap) {
    if (n <= 0 || alpha == 0.0f)
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int kx = (incx > 0) ? 0 : (n - 1) * (-incx);
    int ix = kx;

    if (upper) {
        int kk = 0;
        for (int j = 0; j < n; j++) {
            float temp = alpha * x[ix];
            int k = kk;
            for (int i = 0; i <= j; i++) {
                ap[k] += x[kx + (i * incx)] * temp;
                k++;
            }
            kk += (j + 1);
            ix += incx;
        }
    } else {
        int kk = 0;
        for (int j = 0; j < n; j++) {
            float temp = alpha * x[ix];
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
 * Single precision symmetric packed rank-1 update (Fortran wrapper)
 */
void sspr_(const char *uplo, const int *n, const float *alpha, const float *x, const int *incx, float *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !ap)
        return;
    sspr_ref(*uplo, *n, *alpha, x, *incx, ap);
}

