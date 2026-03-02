/**
 * @file zscal.c
 * @brief Reference implementation of ZSCAL (Complex double precision scale vector)
 *
 * ZSCAL: x := alpha * x (complex double precision)
 */
#include <blas_reference.h>

/**
 * Complex double precision scale vector
 */
BLAS_L1_KERNEL
void zscal_ref(int n, double _Complex alpha, double _Complex *x, int incx) {
    if (n <= 0)
        return;

    int ix = (incx > 0) ? 0 : (n - 1) * (-incx);

    for (int i = 0; i < n; i++) {
        x[ix] *= alpha;
        ix += incx;
    }
}

FBR_EXPORT void cblas_zscal(int n, const double _Complex *alpha, double _Complex *x, int incx) {
    zscal_ref(n, *alpha, x, incx);
}

