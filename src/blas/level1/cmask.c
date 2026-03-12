#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CMASK - Filter vector elements by mask (complex single) */

BLAS_L1_KERNEL
static inline void cmask_ref(int n, const float _Complex *x, int incx, const int *mask, float _Complex *y, int incy) {
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            if (mask[i])
                y[i] = x[i];
        }
    } else {
        int ix = (incx > 0) ? 0 : (1 - n) * incx;
        int iy = (incy > 0) ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++) {
            if (mask[i])
                y[iy] = x[ix];
            ix += incx;
            iy += incy;
        }
    }
}

/* CBLAS interface: cblas_cmask(N, X, INCX, MASK, Y, INCY) */
FBR_EXPORT void cblas_cmask(int n, const float _Complex *x, int incx, const int *mask, float _Complex *y, int incy) {
    cmask_ref(n, x, incx, mask, y, incy);
}

FBR_EXPORT void cmask_(const int *n, const float _Complex *x, const int *incx, const int *mask, float _Complex *y, const int *incy) {
    cmask_ref(*n, x, *incx, mask, y, *incy);
}
