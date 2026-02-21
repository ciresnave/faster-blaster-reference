/**
 * @file sher2.c
 * @brief SHER2 - Single Hermitian Rank-2 Update
 * A := alpha*x*y**T + alpha*y*x**T + A (symmetric for real)
 */

#include <blas_reference.h>

void sher2_(const char *uplo, const int *n, const float *alpha,
            const float *x, const int *incx, const float *y, const int *incy,
            float *a, const int *lda)
{
    if (*n <= 0 || *alpha == 0.0f) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int kx = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    int ky = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    if (upper) {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < *n; j++) {
            float temp1 = *alpha * y[jy];
            float temp2 = *alpha * x[jx];
            int ix = kx;
            int iy = ky;
            for (int i = 0; i <= j; i++) {
                a[i + j * (*lda)] += x[ix] * temp1 + y[iy] * temp2;
                ix += *incx;
                iy += *incy;
            }
            jx += *incx;
            jy += *incy;
        }
    } else {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < *n; j++) {
            float temp1 = *alpha * y[jy];
            float temp2 = *alpha * x[jx];
            int ix = jx;
            int iy = jy;
            for (int i = j; i < *n; i++) {
                a[i + j * (*lda)] += x[ix] * temp1 + y[iy] * temp2;
                ix += *incx;
                iy += *incy;
            }
            jx += *incx;
            jy += *incy;
        }
    }
}

