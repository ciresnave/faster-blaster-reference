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

FBR_EXPORT void cblas_cswap(int n, float _Complex *x, int incx, float _Complex *y, int incy) {
    cswap_ref(n, x, incx, y, incy);
}

