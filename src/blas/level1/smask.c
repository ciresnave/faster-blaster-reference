#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SMASK - Filter vector elements by mask (single precision) */

/* CBLAS interface: cblas_smask(N, X, INCX, MASK, Y, INCY) */
FBR_EXPORT void cblas_smask(int n, const float *x, int incx, const int *mask, float *y, int incy) {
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

FBR_EXPORT void smask_(const int *n, const float *x, const int *incx, const int *mask, float *y, const int *incy) {
    cblas_smask(*n, x, *incx, mask, y, *incy);
}
