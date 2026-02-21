/**
 * @file dhpmv.c
 * @brief DHPMV - Double Hermitian Packed Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is hermitian in packed storage
 */

#include <blas_reference.h>

void dhpmv_(char* uplo, int* n, double* alpha, double* ap, double* x, int* incx, double* beta, double* y, int* incy)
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
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            double temp1 = *alpha * x[jx];
            double temp2 = 0.0;
            int ix = kx;
            int iy = ky;
            for (int k = kk; k < kk + j; k++) {
                y[iy] += temp1 * ap[k];
                temp2 += ap[k] * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += temp1 * ap[kk + j] + *alpha * temp2;
            jx += *incx;
            jy += *incy;
            kk += j + 1;
        }
    } else {
        int jx = kx;
        int jy = ky;
        int kk = 0;
        for (int j = 0; j < *n; j++) {
            double temp1 = *alpha * x[jx];
            double temp2 = 0.0;
            y[jy] += temp1 * ap[kk];
            int ix = jx;
            int iy = jy;
            int k = kk + 1;
            for (int i = j + 1; i < *n; i++) {
                ix += *incx;
                iy += *incy;
                y[iy] += temp1 * ap[k];
                temp2 += ap[k] * x[ix];
                k++;
            }
            y[jy] += *alpha * temp2;
            jx += *incx;
            jy += *incy;
            kk += *n - j;
        }
    }
}

