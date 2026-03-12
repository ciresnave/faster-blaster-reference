/**
 * @file icamax.c
 * @brief Reference implementation of ICAMAX (Complex single precision index of maximum absolute value)
 *
 * ICAMAX: result = index i where |x_i| is maximum (absolute value of complex number)
 *
 * Returns 1-based index for BLAS compatibility.
 */
#include <blas_reference.h>

/**
 * Complex single precision index of maximum absolute value (1-based indexing)
 */
BLAS_L1_KERNEL
int icamax_ref(int n, const float _Complex *x, int incx) {
    if (n <= 0)
        return 0;
    if (incx <= 0)
        return 0;

    int max_idx = 1;
    float max_val = cabsf(x[0]);

    int ix = incx;
    for (int i = 2; i <= n; i++) {
        float absval = cabsf(x[ix]);
        if (absval > max_val) {
            max_val = absval;
            max_idx = i;
        }
        ix += incx;
    }

    return max_idx;
}

FBR_EXPORT int icamax_(const int *n_ptr, const float _Complex *x, const int *incx_ptr) {
    return icamax_ref(*n_ptr, x, *incx_ptr);
}

FBR_EXPORT int cblas_icamax(int n, const float _Complex *x, int incx) {
    return icamax_ref(n, x, incx) - 1; /* CBLAS returns 0-based index */
}

