#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* DMASK - Filter vector elements by mask (double precision) */

BLAS_L1_KERNEL
static inline void dmask_ref(int n, const double *x, int incx, const int *mask, double *y, int incy) {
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

/* Fortran interface: DMASK_(N, X, INCX, MASK, Y, INCY) */
void dmask_(const int *n_ptr, const double *x, const int *incx_ptr, const int *mask, double *y, const int *incy_ptr) {
    dmask_ref(*n_ptr, x, *incx_ptr, mask, y, *incy_ptr);
}

/* CBLAS interface: cblas_dmask(N, X, INCX, MASK, Y, INCY) */
void cblas_dmask(int n, const double *x, int incx, const int *mask, double *y, int incy) {
    dmask_ref(n, x, incx, mask, y, incy);
}
