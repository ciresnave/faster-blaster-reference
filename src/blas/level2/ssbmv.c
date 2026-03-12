/**
 * @file ssbmv.c
 * @brief SSBMV - Single Symmetric Banded Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric banded
 */

#include <blas_reference.h>

/**
 * Single precision symmetric banded matrix-vector multiply
 *
 * @param uplo 'U' for upper triangular, 'L' for lower triangular
 * @param n Dimension of A
 * @param k Number of sub/superdiagonals
 * @param alpha Scalar multiplier
 * @param a Banded storage matrix (n x (k+1)), column-major
 * @param lda Leading dimension of a (at least k+1)
 * @param x Input vector (n elements)
 * @param incx Stride for x
 * @param beta Scalar multiplier for y
 * @param y Output vector (n elements, modified in-place)
 * @param incy Stride for y
 */
FBR_EXPORT __attribute__((noinline)) void ssbmv_ref(char uplo, int n, int k, float alpha, const float *a, int lda,
                                                    const float *x, int incx, float beta, float *y, int incy) {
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

    if (upper) {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < n; j++) {
            float temp1 = alpha * x[jx];
            float temp2 = 0.0f;
            int ix = kx + (j - k > 0 ? j - k : 0) * incx;
            int iy = ky + (j - k > 0 ? j - k : 0) * incy;
            int l = k - j + (j - k > 0 ? j - k : 0);
            for (int i = (j - k > 0 ? j - k : 0); i < j; i++) {
                y[iy] += temp1 * a[l + j * lda];
                temp2 += a[l + j * lda] * x[ix];
                ix += incx;
                iy += incy;
                l++;
            }
            y[jy] += temp1 * a[k + j * lda] + alpha * temp2;
            jx += incx;
            jy += incy;
        }
    } else {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < n; j++) {
            float temp1 = alpha * x[jx];
            float temp2 = 0.0f;
            y[jy] += temp1 * a[0 + j * lda];
            int ix = jx;
            int iy = jy;
            int l = 1;
            for (int i = j + 1; i < (j + k + 1 < n ? j + k + 1 : n); i++) {
                ix += incx;
                iy += incy;
                y[iy] += temp1 * a[l + j * lda];
                temp2 += a[l + j * lda] * x[ix];
                l++;
            }
            y[jy] += alpha * temp2;
            jx += incx;
            jy += incy;
        }
    }
}

/**
 * Single precision symmetric banded matrix-vector multiply (Fortran wrapper)
 */
void ssbmv_(char *uplo, int *n, int *k, float *alpha, float *a, int *lda, float *x, int *incx, float *beta, float *y,
            int *incy) {
    if (!uplo || !n || !k || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy)
        return;
    ssbmv_ref(*uplo, *n, *k, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

