#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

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

/* CBLAS interface: cblas_dmask(N, X, INCX, MASK, Y, INCY) */
FBR_EXPORT void cblas_dmask(int n, const double *x, int incx, const int *mask, double *y, int incy) {
    dmask_ref(n, x, incx, mask, y, incy);
}

FBR_EXPORT void dmask_(const int *n, const double *x, const int *incx, const int *mask, double *y, const int *incy) {
    dmask_ref(*n, x, *incx, mask, y, *incy);
}
