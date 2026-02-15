#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* ZBATCH - AXPY operation repeated for batch_count vector pairs (complex double) */

BLAS_L1_KERNEL
static inline void zbatch_ref(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count) {
    for (int b = 0; b < batch_count; b++) {
        double _Complex *y_ptr = y + b * (incy == 1 ? n : n * incy);
        const double _Complex *x_ptr = x + b * (incx == 1 ? n : n * incx);
        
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
    }
}

/* Fortran interface: ZBATCH_(N, ALPHA, X, INCX, Y, INCY, BATCH_COUNT) */
void zbatch_(const int *n_ptr, const double _Complex *alpha_ptr, const double _Complex *x, const int *incx_ptr, double _Complex *y, const int *incy_ptr, const int *batch_count_ptr) {
    zbatch_ref(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *batch_count_ptr);
}

/* CBLAS interface: cblas_zbatch(N, ALPHA, X, INCX, Y, INCY, BATCH_COUNT) */
void cblas_zbatch(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy, int batch_count) {
    zbatch_ref(n, alpha, x, incx, y, incy, batch_count);
}
