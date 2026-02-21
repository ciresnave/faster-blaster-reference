/**
 * @file sspmv.c
 * @brief SSPMV - Single Symmetric Packed Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric stored in packed format
 */

#include <blas_reference.h>

/**
 * Single precision symmetric packed matrix-vector multiply
 *
 * @param uplo 'U' for upper, 'L' for lower
 * @param n Dimension of A
 * @param alpha Scalar multiplier
 * @param ap Packed storage matrix (column-major, lower/upper triangle)
 * @param x Input vector (n elements)
 * @param incx Stride for x
 * @param beta Scalar multiplier for y
 * @param y Output vector (n elements, modified in-place)
 * @param incy Stride for y
 */
__attribute__((noinline)) void sspmv_ref(char uplo, int n, float alpha, const float *ap, const float *x, int incx,
                                         float beta, float *y, int incy) {
    if (n <= 0)
        return;
    if (alpha == 0.0f && beta == 1.0f)
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int kx = (incx > 0) ? 0 : (n - 1) * (-incx);
    int ky = (incy > 0) ? 0 : (n - 1) * (-incy);

    // Scale y by beta
    if (beta == 0.0f) {
        int iy = ky;
        for (int i = 0; i < n; i++) {
            y[iy] = 0.0f;
            iy += incy;
        }
    } else if (beta != 1.0f) {
        int iy = ky;
        for (int i = 0; i < n; i++) {
            y[iy] *= beta;
            iy += incy;
        }
    }

    if (alpha == 0.0f)
        return;

    int ix = kx;
    int iy = ky;

    if (upper) {
        int kk = 0;
        for (int j = 0; j < n; j++) {
            float temp = alpha * x[ix];
            float sum = 0.0f;
            int k = kk;
            for (int i = 0; i < j; i++) {
                y[ky + (i * incy)] += temp * ap[k];
                sum += ap[k] * x[kx + (i * incx)];
                k++;
            }
            y[iy] += temp * ap[k] + alpha * sum;
            kk += (j + 1);
            ix += incx;
            iy += incy;
        }
    } else {
        int kk = 0;
        for (int j = 0; j < n; j++) {
            float temp = alpha * x[ix];
            y[iy] += temp * ap[kk];
            float sum = 0.0f;
            int k = kk + 1;
            for (int i = j + 1; i < n; i++) {
                y[ky + (i * incy)] += temp * ap[k];
                sum += ap[k] * x[kx + (i * incx)];
                k++;
            }
            y[iy] += alpha * sum;
            kk += (n - j);
            ix += incx;
            iy += incy;
        }
    }
}

/**
 * Single precision symmetric packed matrix-vector multiply (Fortran wrapper)
 */
void sspmv_(const char *uplo, const int *n, const float *alpha, const float *ap, const float *x, const int *incx,
            const float *beta, float *y, const int *incy) {
    if (!uplo || !n || !alpha || !ap || !x || !incx || !beta || !y || !incy)
        return;
    sspmv_ref(*uplo, *n, *alpha, ap, x, *incx, *beta, y, *incy);
}

