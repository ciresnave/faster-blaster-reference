/**
 * @file zcopy.c
 * @brief Reference implementation of ZCOPY (Complex double precision copy vector)
 *
 * ZCOPY: y := x (complex double precision)
 */
#include <blas_reference.h>
#include <string.h>

/**
 * Complex double precision copy vector
 */
BLAS_L1_KERNEL
void zcopy_ref(int n, const double _Complex *x, int incx, double _Complex *y, int incy) {
    if (n <= 0)
        return;

    if (incx == 1 && incy == 1) {
        memcpy(y, x, n * sizeof(double _Complex));
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            y[iy] = x[ix];
            ix += incx;
            iy += incy;
        }
    }
}

void zcopy_(const int *n_ptr, const double _Complex *x, const int *incx_ptr, double _Complex *y, const int *incy_ptr) {
    zcopy_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cblas_zcopy(int n, const double _Complex *x, int incx, double _Complex *y, int incy) {
    zcopy_ref(n, x, incx, y, incy);
}

