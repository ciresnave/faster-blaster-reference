/**
 * @file sspmv.c
 * @brief SSPMV - Single Symmetric Packed Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric stored in packed format
 */

#include <blas_reference.h>

void sspmv_(const char *uplo, const int *n, const float *alpha,
             const float *ap, const float *x, const int *incx, 
             const float *beta, float *y, const int *incy)
{
    if (*n <= 0) return;
    if (*alpha == 0.0f && *beta == 1.0f) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    
    if (*beta == 0.0f) {
        int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
        for (int i = 0; i < *n; i++) {
            y[iy] = 0.0f;
            iy += *incy;
        }
    } else if (*beta != 1.0f) {
        int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
        for (int i = 0; i < *n; i++) {
            y[iy] *= *beta;
            iy += *incy;
        }
    }
    
    if (*alpha == 0.0f) return;
    
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    if (upper) {
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            float temp = *alpha * x[ix + j * (*incx)];
            float sum = 0.0f;
            int k = kk;
            for (int i = 0; i < j; i++) {
                y[iy + i * (*incy)] += temp * ap[k];
                sum += ap[k] * x[ix + i * (*incx)];
                k++;
            }
            y[iy + j * (*incy)] += temp * ap[k] + *alpha * sum;
            kk += j + 1;
        }
    } else {
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            float temp = *alpha * x[ix + j * (*incx)];
            y[iy + j * (*incy)] += temp * ap[kk];
            float sum = 0.0f;
            int k = kk + 1;
            for (int i = j + 1; i < *n; i++) {
                y[iy + i * (*incy)] += temp * ap[k];
                sum += ap[k] * x[ix + i * (*incx)];
                k++;
            }
            y[iy + j * (*incy)] += *alpha * sum;
            kk += *n - j;
        }
    }
}

