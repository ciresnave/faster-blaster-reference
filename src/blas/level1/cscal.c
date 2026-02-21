/**
 * @file cscal.c
 * @brief Reference implementation of CSCAL (Complex single precision scale vector)
 *
 * CSCAL: x := alpha * x (complex single precision)
 */
#include <blas_reference.h>

/**
 * Complex single precision scale vector
 */
BLAS_L1_KERNEL
void cscal_ref(int n, float _Complex alpha, float _Complex *x, int incx) {
    if (n <= 0)
        return;

    int ix = (incx > 0) ? 0 : (n - 1) * (-incx);

    for (int i = 0; i < n; i++) {
        x[ix] *= alpha;
        ix += incx;
    }
}

void cscal_(const int *n_ptr, const float _Complex *alpha_ptr, float _Complex *x, const int *incx_ptr) {
    cscal_ref(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

void cblas_cscal(int n, const float _Complex *alpha, float _Complex *x, int incx) {
    cscal_ref(n, *alpha, x, incx);
}

