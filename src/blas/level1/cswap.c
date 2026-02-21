/**
 * @file cswap.c
 * @brief Reference implementation of CSWAP (Complex single precision swap vectors)
 *
 * CSWAP: swap x and y (complex single precision)
 */
#include <blas_reference.h>

/**
 * Complex single precision swap vectors
 */
BLAS_L1_KERNEL
void cswap_ref(int n, float _Complex *x, int incx, float _Complex *y, int incy) {
    if (n <= 0)
        return;

    int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
    int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

    for (int i = 0; i < n; i++) {
        float _Complex tmp = x[ix];
        x[ix] = y[iy];
        y[iy] = tmp;
        ix += incx;
        iy += incy;
    }
}

void cswap_(const int *n_ptr, float _Complex *x, const int *incx_ptr, float _Complex *y, const int *incy_ptr) {
    cswap_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cblas_cswap(int n, float _Complex *x, int incx, float _Complex *y, int incy) {
    cswap_ref(n, x, incx, y, incy);
}

