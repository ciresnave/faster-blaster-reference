#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* ZMASK - Filter vector elements by mask (complex double) */

BLAS_L1_KERNEL
static inline void zmask_ref(int n, const double _Complex *x, int incx, const int *mask, double _Complex *y, int incy) {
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

/* Fortran interface: ZMASK_(N, X, INCX, MASK, Y, INCY) */
void zmask_(const int *n_ptr, const double _Complex *x, const int *incx_ptr, const int *mask, double _Complex *y, const int *incy_ptr) {
    zmask_ref(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

/* CBLAS interface: cblas_zmask(N, X, INCX, MASK, Y, INCY) */
void cblas_zmask(int n, const double _Complex *x, int incx, const int *mask, double _Complex *y, int incy) {
    zmask_ref(n, x, incx, mask, y, incy);
}
