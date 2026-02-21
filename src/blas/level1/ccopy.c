/**
 * @file ccopy.c
 * @brief Reference implementation of CCOPY (Complex single precision copy vector)
 *
 * CCOPY: y := x (complex single precision)
 */
#include <blas_reference.h>
#include <string.h>

/**
 * Complex single precision copy vector
 */
BLAS_L1_KERNEL
void ccopy_ref(int n, const float _Complex *x, int incx, float _Complex *y, int incy) {
    if (n <= 0)
        return;

    if (incx == 1 && incy == 1) {
        memcpy(y, x, n * sizeof(float _Complex));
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

void ccopy_(const int *n_ptr, const float _Complex *x, const int *incx_ptr, float _Complex *y, const int *incy_ptr) {
    ccopy_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cblas_ccopy(int n, const float _Complex *x, int incx, float _Complex *y, int incy) {
    ccopy_ref(n, x, incx, y, incy);
}

