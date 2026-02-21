/**
 * @file sspr.c
 * @brief SSPR - Single Symmetric Packed Rank-1 Update
 * A := alpha*x*x**T + A where A is symmetric stored in packed format
 */

#include <blas_reference.h>

void sspr_(const char *uplo, const int *n, const float *alpha,
             const float *x, const int *incx, float *ap)
{
    if (*n <= 0 || *alpha == 0.0f) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    
    if (upper) {
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            float temp = *alpha * x[ix + j * (*incx)];
            int k = kk;
            for (int i = 0; i <= j; i++) {
                ap[k] += x[ix + i * (*incx)] * temp;
                k++;
            }
            kk += j + 1;
        }
    } else {
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            float temp = *alpha * x[ix + j * (*incx)];
            int k = kk;
            for (int i = j; i < *n; i++) {
                ap[k] += x[ix + i * (*incx)] * temp;
                k++;
            }
            kk += *n - j;
        }
    }
}

