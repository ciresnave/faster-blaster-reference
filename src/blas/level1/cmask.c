#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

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

/* Fortran interface: CMASK_(N, X, INCX, MASK, Y, INCY) */
void cmask_(const int *n_ptr, const float _Complex *x, const int *incx_ptr, const int *mask, float _Complex *y, const int *incy_ptr) {
    cmask_ref(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

/* CBLAS interface: cblas_cmask(N, X, INCX, MASK, Y, INCY) */
void cblas_cmask(int n, const float _Complex *x, int incx, const int *mask, float _Complex *y, int incy) {
    cmask_ref(n, x, incx, mask, y, incy);
}
