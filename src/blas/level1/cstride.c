#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CSTRIDE - AXPY operation with stride offset (complex single) */

BLAS_L1_KERNEL
static inline void cstride_ref(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int stride) {
    int y_offset = 0;
    int x_offset = 0;
    for (int s = 0; s < stride; s++) {
        float _Complex *y_ptr = y + y_offset;
        const float _Complex *x_ptr = x + x_offset;
        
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

/* CBLAS interface: cblas_cstride(N, ALPHA, X, INCX, Y, INCY, STRIDE) */
FBR_EXPORT void cblas_cstride(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy, int stride) {
    cstride_ref(n, alpha, x, incx, y, incy, stride);
}

FBR_EXPORT void cstride_(const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx, float _Complex *y, const int *incy, const int *stride) {
    cstride_ref(*n, *alpha, x, *incx, y, *incy, *stride);
}
