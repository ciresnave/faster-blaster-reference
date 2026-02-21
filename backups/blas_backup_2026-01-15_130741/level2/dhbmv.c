/**
 * @file dhbmv.c
 * @brief DHBMV - Double Hermitian Banded Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is hermitian banded (symmetric for real)
 */

#include <blas_reference.h>

void dhbmv_(const char *uplo, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy)
{
    if (*n <= 0) return;
    if (*alpha == 0.0 && *beta == 1.0) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int kx = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    int ky = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    if (*beta == 0.0) {
        int iy = ky;
        for (int i = 0; i < *n; i++) {
            y[iy] = 0.0;
            iy += *incy;
        }
    } else if (*beta != 1.0) {
        int iy = ky;
        for (int i = 0; i < *n; i++) {
            y[iy] *= *beta;
            iy += *incy;
        }
    }
    
    if (*alpha == 0.0) return;
    
    if (upper) {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < *n; j++) {
            double temp1 = *alpha * x[jx];
            double temp2 = 0.0;
            int ix = kx + (j - *k > 0 ? j - *k : 0) * (*incx);
            int iy = ky + (j - *k > 0 ? j - *k : 0) * (*incy);
            int l = *k - j + (j - *k > 0 ? j - *k : 0);
            for (int i = (j - *k > 0 ? j - *k : 0); i < j; i++) {
                y[iy] += temp1 * a[l + j * (*lda)];
                temp2 += a[l + j * (*lda)] * x[ix];
                ix += *incx;
                iy += *incy;
                l++;
            }
            y[jy] += temp1 * a[*k + j * (*lda)] + *alpha * temp2;
            jx += *incx;
            jy += *incy;
        }
    } else {
        int jx = kx;
        int jy = ky;
        for (int j = 0; j < *n; j++) {
            double temp1 = *alpha * x[jx];
            double temp2 = 0.0;
            y[jy] += temp1 * a[0 + j * (*lda)];
            int ix = jx;
            int iy = jy;
            int l = 1;
            for (int i = j + 1; i < (j + *k + 1 < *n ? j + *k + 1 : *n); i++) {
                ix += *incx;
                iy += *incy;
                y[iy] += temp1 * a[l + j * (*lda)];
                temp2 += a[l + j * (*lda)] * x[ix];
                l++;
            }
            y[jy] += *alpha * temp2;
            jx += *incx;
            jy += *incy;
        }
    }
}

