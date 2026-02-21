/**
 * @file dspr2.c
 * @brief DSPR2 - Double Symmetric Packed Rank-2 Update
 * A := alpha*x*y**T + alpha*y*x**T + A
 */

#include <blas_reference.h>

void dspr2_(const char *uplo, const int *n, const double *alpha,
             const double *x, const int *incx, const double *y, const int *incy,
             double *ap)
{
    if (*n <= 0 || *alpha == 0.0) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    if (upper) {
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            double temp1 = *alpha * y[iy + j * (*incy)];
            double temp2 = *alpha * x[ix + j * (*incx)];
            int k = kk;
            for (int i = 0; i <= j; i++) {
                ap[k] += x[ix + i * (*incx)] * temp1 + y[iy + i * (*incy)] * temp2;
                k++;
            }
            kk += j + 1;
        }
    } else {
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            double temp1 = *alpha * y[iy + j * (*incy)];
            double temp2 = *alpha * x[ix + j * (*incx)];
            int k = kk;
            for (int i = j; i < *n; i++) {
                ap[k] += x[ix + i * (*incx)] * temp1 + y[iy + i * (*incy)] * temp2;
                k++;
            }
            kk += *n - j;
        }
    }
}

