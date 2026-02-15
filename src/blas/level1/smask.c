#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* SMASK - Filter vector elements by mask (single precision) */

BLAS_L1_KERNEL
static inline void smask_ref(int n, const float *x, int incx, const int *mask, float *y, int incy) {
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

/* Fortran interface: SMASK_(N, X, INCX, MASK, Y, INCY) */
void smask_(const int *n_ptr, const float *x, const int *incx_ptr, const int *mask, float *y, const int *incy_ptr) {
    smask_ref(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

/* CBLAS interface: cblas_smask(N, X, INCX, MASK, Y, INCY) */
void cblas_smask(int n, const float *x, int incx, const int *mask, float *y, int incy) {
    smask_ref(n, x, incx, mask, y, incy);
}
