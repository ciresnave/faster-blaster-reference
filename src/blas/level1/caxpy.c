/**
 * @file caxpy.c
 * @brief Reference implementation of CAXPY (Complex single precision AXPy)
 *
 * CAXPY: y := alpha*x + y (complex single precision)
 */
#include <blas_reference.h>

/**
 * Complex single precision multiplication
 */
static inline float _Complex cmul_f(float _Complex a, float _Complex b) {
    return (a * b);
}

/**
 * Complex single precision vector y := alpha*x + y
 */
BLAS_L1_KERNEL
void caxpy_ref(int n, float _Complex alpha, const float _Complex *x, int incx, float _Complex *y, int incy) {
    if (n <= 0)
        return;
    if (alpha == 0.0f)
        return;

    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            y[i] += alpha * x[i];
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            y[iy] += alpha * x[ix];
            ix += incx;
            iy += incy;
        }
    }
}

void caxpy_(const int *n_ptr, const float _Complex *alpha_ptr, const float _Complex *x, const int *incx_ptr,
            float _Complex *y, const int *incy_ptr) {
    caxpy_ref(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cblas_caxpy(int n, const float _Complex *alpha, const float _Complex *x, int incx, float _Complex *y, int incy) {
    caxpy_ref(n, *alpha, x, incx, y, incy);
}

