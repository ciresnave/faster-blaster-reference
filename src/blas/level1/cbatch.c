#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* CBATCH - AXPY operation repeated for batch_count vector pairs (complex single) */

BLAS_L1_KERNEL
static inline void cbatch_ref(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count) {
    for (int b = 0; b < batch_count; b++) {
        float _Complex *y_ptr = y + b * (incy == 1 ? n : n * incy);
        const float _Complex *x_ptr = x + b * (incx == 1 ? n : n * incx);
        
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

/* Fortran interface: CBATCH_(N, ALPHA, X, INCX, Y, INCY, BATCH_COUNT) */
void cbatch_(const int *n_ptr, const float _Complex *alpha_ptr, const float _Complex *x, const int *incx_ptr, float _Complex *y, const int *incy_ptr, const int *batch_count_ptr) {
    cbatch_ref(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr, *batch_count_ptr);
}

/* CBLAS interface: cblas_cbatch(N, ALPHA, X, INCX, Y, INCY, BATCH_COUNT) */
void cblas_cbatch(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count) {
    cbatch_ref(n, alpha, x, incx, y, incy, batch_count);
}
