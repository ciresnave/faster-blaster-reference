#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* DSTRIDE - AXPY operation with stride offset (double precision) */

BLAS_L1_KERNEL
static inline void dstride_ref(int n, double alpha, const double *x, int incx, double *y, int incy, int stride) {
    int y_offset = 0;
    int x_offset = 0;
    for (int s = 0; s < stride; s++) {
        double *y_ptr = y + y_offset;
        const double *x_ptr = x + x_offset;
        
        if (incx == 1 && incy == 1) {
            for (int i = 0; i < n; i++) {
                y_ptr[i] += alpha * x_ptr[i];
            }
        } else {
            int ix = (incx > 0) ? 0 : (1 - n) * incx;
            int iy = (incy > 0) ? 0 : (1 - n) * incy;
            for (int i = 0; i < n; i++) {
                y_ptr[iy] += alpha * x_ptr[ix];
                ix += incx;
                iy += incy;
            }
        }
        x_offset += n * incx;
        y_offset += n * incy;
    }
}

/* Fortran interface: DSTRIDE_(N, ALPHA, X, INCX, Y, INCY, STRIDE) */
void dstride_(const int *n_ptr, const double *alpha_ptr, const double *x, const int *incx_ptr, double *y, const int *incy_ptr, const int *stride_ptr) {
    dstride_ref(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *stride_ptr);
}

/* CBLAS interface: cblas_dstride(N, ALPHA, X, INCX, Y, INCY, STRIDE) */
void cblas_dstride(int n, double alpha, const double *x, int incx, double *y, int incy, int stride) {
    dstride_ref(n, alpha, x, incx, y, incy, stride);
}
