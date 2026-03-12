#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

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

/* CBLAS interface: cblas_cbatch(N, ALPHA, X, INCX, Y, INCY, BATCH_COUNT) */
FBR_EXPORT void cblas_cbatch(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int batch_count) {
    cbatch_ref(n, alpha, x, incx, y, incy, batch_count);
}

FBR_EXPORT void cbatch_(const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx, float _Complex *y, const int *incy, const int *batch_count) {
    cbatch_ref(*n, *alpha, x, *incx, y, *incy, *batch_count);
}
