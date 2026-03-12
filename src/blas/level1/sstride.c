#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SSTRIDE - AXPY operation with stride offset (single precision) */

BLAS_L1_KERNEL
static inline void sstride_ref(int n, float alpha, const float *x, int incx, float *y, int incy, int stride) {
    int y_offset = 0;
    int x_offset = 0;
    for (int s = 0; s < stride; s++) {
        float *y_ptr = y + y_offset;
        const float *x_ptr = x + x_offset;
        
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

/* CBLAS interface: cblas_sstride(N, ALPHA, X, INCX, Y, INCY, STRIDE) */
FBR_EXPORT void cblas_sstride(int n, float alpha, const float *x, int incx, float *y, int incy, int stride) {
    sstride_ref(n, alpha, x, incx, y, incy, stride);
}

FBR_EXPORT void sstride_(const int *n, const float *alpha, const float *x, const int *incx, float *y, const int *incy, const int *stride) {
    sstride_ref(*n, *alpha, x, *incx, y, *incy, *stride);
}
