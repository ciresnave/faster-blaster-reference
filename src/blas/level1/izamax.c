/**
 * @file izamax.c
 * @brief Reference implementation of IZAMAX (Complex double precision index of maximum absolute value)
 *
 * IZAMAX: result = index i where |x_i| is maximum (absolute value of complex number)
 *
 * Returns 1-based index for BLAS compatibility.
 */
#include <blas_reference.h>

/**
 * Complex double precision index of maximum absolute value (1-based indexing)
 */
BLAS_L1_KERNEL
int izamax_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0)
        return 0;
    if (incx <= 0)
        return 0;

    int max_idx = 1;
    double max_val = cabs(x[0]);

    int ix = incx;
    for (int i = 2; i <= n; i++) {
        double absval = cabs(x[ix]);
        if (absval > max_val) {
            max_val = absval;
            max_idx = i;
        }
        ix += incx;
    }

    return max_idx;
}

int izamax_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return izamax_ref(*n_ptr, x, *incx_ptr);
}

FBR_EXPORT int cblas_izamax(int n, const double _Complex *x, int incx) {
    return izamax_ref(n, x, incx) - 1; /* CBLAS returns 0-based index */
}

