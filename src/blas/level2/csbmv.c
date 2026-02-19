/**
 * @file csbmv.c
 * @brief CSBMV - Complex single precision Symmetric Banded Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric banded
 */

#include <blas_complex.h>
#include <blas_reference.h>
#include <complex.h>


/**
 * Complex single precision symmetric banded matrix-vector multiply
 */
__attribute__((noinline)) void csbmv_ref(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                                         const float_complex *x, int incx, float_complex beta, float_complex *y,
                                         int incy) {
    if (n <= 0)
        return;

    if ((__real__(beta) == 1.0f && __imag__(beta) == 0.0f) && (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f))
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int kx = (incx > 0) ? 0 : (n - 1) * (-incx);
    int ky = (incy > 0) ? 0 : (n - 1) * (-incy);

    // Scale y by beta
    if (__real__(beta) == 0.0f && __imag__(beta) == 0.0f) {
        int iy = ky;
        for (int i = 0; i < n; i++) {
            __real__(y[iy]) = 0.0f;
            __imag__(y[iy]) = 0.0f;
            iy += incy;
        }
    } else if (!(__real__(beta) == 1.0f && __imag__(beta) == 0.0f)) {
        int iy = ky;
        for (int i = 0; i < n; i++) {
            y[iy] = y[iy] * beta;
            iy += incy;
        }
    }

    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f)
        return;

    if (upper) {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < n; j++) {
            float_complex temp1 = alpha * x[jx];
            float_complex temp2 = (float_complex){0.0f, 0.0f};
            int m = (k < j) ? k : j;
            int ix = jx - (m * incx);
            int iy = jy - (m * incy);
            for (int i = j - m; i < j; i++) {
                y[iy] = y[iy] + temp1 * a[k + i - j + (j * lda)];
                temp2 = temp2 + a[k + i - j + (j * lda)] * x[ix];
                ix += incx;
                iy += incy;
            }
            y[jy] = y[jy] + temp1 * a[k + (j * lda)] + alpha * temp2;
            jx += incx;
            jy += incy;
        }
    } else {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < n; j++) {
            float_complex temp1 = alpha * x[jx];
            float_complex temp2 = (float_complex){0.0f, 0.0f};
            y[jy] = y[jy] + temp1 * a[0 + (j * lda)];
            int m = ((n - j - 1) < k) ? (n - j - 1) : k;
            int ix = jx + incx;
            int iy = jy + incy;
            for (int i = 1; i <= m; i++) {
                y[iy] = y[iy] + temp1 * a[i + (j * lda)];
                temp2 = temp2 + a[i + (j * lda)] * x[ix];
                ix += incx;
                iy += incy;
            }
            y[jy] = y[jy] + alpha * temp2;
            jx += incx;
            jy += incy;
        }
    }
}

/**
 * Complex single precision symmetric banded matrix-vector multiply (Fortran wrapper)
 */
void csbmv_(char *uplo, int *n, int *k, float_complex *alpha, float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy) {
    if (!uplo || !n || !k || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    csbmv_ref(*uplo, *n, *k, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}
