/**
 * @file dher.c
 * @brief DHER - Double Hermitian Rank-1 Update
 * A := alpha*x*x**T + A (symmetric for real)
 */

#include <blas_reference.h>

void dher_(const char *uplo, const int *n, const double *alpha,
           const double *x, const int *incx, double *a, const int *lda)
{
    if (*n <= 0 || *alpha == 0.0) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    int kx = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    
    if (upper) {
        int jx = kx;
        for (int j = 0; j < *n; j++) {
            double temp = *alpha * x[jx];
            int ix = kx;
            for (int i = 0; i <= j; i++) {
                a[i + j * (*lda)] += x[ix] * temp;
                ix += *incx;
            }
            jx += *incx;
        }
    } else {
        int jx = kx;
        for (int j = 0; j < *n; j++) {
            double temp = *alpha * x[jx];
            int ix = jx;
            for (int i = j; i < *n; i++) {
                a[i + j * (*lda)] += x[ix] * temp;
                ix += *incx;
            }
            jx += *incx;
        }
    }
}

