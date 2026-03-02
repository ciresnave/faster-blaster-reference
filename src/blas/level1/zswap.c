/**
 * @file zswap.c
 * @brief Reference implementation of ZSWAP (Complex double precision swap vectors)
 *
 * ZSWAP: swap x and y (complex double precision)
 */
#include <blas_reference.h>

/**
 * Complex double precision swap vectors
 */
BLAS_L1_KERNEL
void zswap_ref(int n, double _Complex *x, int incx, double _Complex *y, int incy) {
    if (n <= 0)
        return;

    int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
    int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

    for (int i = 0; i < n; i++) {
        double _Complex tmp = x[ix];
        x[ix] = y[iy];
        y[iy] = tmp;
        ix += incx;
        iy += incy;
    }
}

FBR_EXPORT void cblas_zswap(int n, double _Complex *x, int incx, double _Complex *y, int incy) {
    zswap_ref(n, x, incx, y, incy);
}

