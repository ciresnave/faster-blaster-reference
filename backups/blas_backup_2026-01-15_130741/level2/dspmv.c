/**
 * @file dspmv.c
 * @brief DSPMV - Double Symmetric Packed Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric stored in packed format
 */

#include <blas_reference.h>

void dspmv_(const char *uplo, const int *n, const double *alpha,
             const double *ap, const double *x, const int *incx, 
             const double *beta, double *y, const int *incy)
{
    if (*n <= 0) return;
    if (*alpha == 0.0 && *beta == 1.0) return;
    
    int upper = (*uplo == 'U' || *uplo == 'u');
    
    // Scale y by beta
    if (*beta == 0.0) {
        int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
        for (int i = 0; i < *n; i++) {
            y[iy] = 0.0;
            iy += *incy;
        }
    } else if (*beta != 1.0) {
        int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
        for (int i = 0; i < *n; i++) {
            y[iy] *= *beta;
            iy += *incy;
        }
    }
    
    if (*alpha == 0.0) return;
    
    int ix = (*incx > 0) ? 0 : (*n - 1) * (-*incx);
    int iy = (*incy > 0) ? 0 : (*n - 1) * (-*incy);
    
    if (upper) {
        // Upper packed storage: ap[k] = A[i,j] where k = i + j*(j+1)/2, i<=j
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            double temp = *alpha * x[ix + j * (*incx)];
            double sum = 0.0;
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
        // Lower packed storage: ap[k] = A[i,j] where k = i + (2n-j-1)*j/2, i>=j
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            double temp = *alpha * x[ix + j * (*incx)];
            y[iy + j * (*incy)] += temp * ap[kk];
            double sum = 0.0;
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

