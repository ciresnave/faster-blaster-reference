/**
 * @file sspr2.c
 * @brief SSPR2 - Single Symmetric Packed Rank-2 Update
 * A := alpha*x*y**T + alpha*y*x**T + A
 */

#include <blas_reference.h>

/* Single precision symmetric packed rank-2 update (C calling convention) */
__attribute__((noinline)) void sspr2_ref(char uplo, int n, float alpha, const float *x, int incx, const float *y,
                                         int incy, float *ap) {
    if (n <= 0 || alpha == 0.0f)
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
    int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

    if (upper) {
        /* Upper triangle: k = i + j*(j+1)/2 for i <= j */
        int kk = 0;
        for (int j = 0; j < n; j++) {
            float temp1 = alpha * y[iy + j * incy];
            float temp2 = alpha * x[ix + j * incx];
            int k = kk;
            for (int i = 0; i <= j; i++) {
                ap[k] += x[ix + i * incx] * temp1 + y[iy + i * incy] * temp2;
                k++;
            }
            kk += j + 1;
        }
    } else {
        /* Lower triangle: k = i + (2n-j-1)*j/2 for i >= j */
        int kk = 0;
        for (int j = 0; j < n; j++) {
            float temp1 = alpha * y[iy + j * incy];
            float temp2 = alpha * x[ix + j * incx];
            int k = kk;
            for (int i = j; i < n; i++) {
                ap[k] += x[ix + i * incx] * temp1 + y[iy + i * incy] * temp2;
                k++;
            }
            kk += n - j;
        }
    }
}

/* Fortran wrapper (pass-by-reference convention) */
void sspr2_(const char *uplo, const int *n, const float *alpha, const float *x, const int *incx, const float *y,
            const int *incy, float *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !ap)
        return;
    sspr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, ap);
}

