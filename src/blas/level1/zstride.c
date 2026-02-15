#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* ZSTRIDE - AXPY operation with stride offset (complex double) */

BLAS_L1_KERNEL
static inline void zstride_ref(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy, int stride) {
    int y_offset = 0;
    int x_offset = 0;
    for (int s = 0; s < stride; s++) {
        double _Complex *y_ptr = y + y_offset;
        const double _Complex *x_ptr = x + x_offset;
        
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

/* Fortran interface: ZSTRIDE_(N, ALPHA, X, INCX, Y, INCY, STRIDE) */
void zstride_(const int *n_ptr, const double _Complex *alpha_ptr, const double _Complex *x, const int *incx_ptr, double _Complex *y, const int *incy_ptr, const int *stride_ptr) {
    zstride_ref(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *stride_ptr);
}

/* CBLAS interface: cblas_zstride(N, ALPHA, X, INCX, Y, INCY, STRIDE) */
void cblas_zstride(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy, int stride) {
    zstride_ref(n, alpha, x, incx, y, incy, stride);
}
