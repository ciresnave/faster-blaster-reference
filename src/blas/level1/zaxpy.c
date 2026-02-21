/**
 * @file zaxpy.c
 * @brief Reference implementation of ZAXPY (Complex double precision AXPy)
 *
 * ZAXPY: y := alpha*x + y (complex double precision)
 */
#include <blas_reference.h>

/**
 * Complex double precision multiplication
 */
static inline double _Complex zmul_d(double _Complex a, double _Complex b) {
    return (a * b);
}

/**
 * Complex double precision vector y := alpha*x + y
 */
BLAS_L1_KERNEL
void zaxpy_ref(int n, double _Complex alpha, const double _Complex *x, int incx, double _Complex *y, int incy) {
    if (n <= 0)
        return;
    if (alpha == 0.0)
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

void zaxpy_(const int *n_ptr, const double _Complex *alpha_ptr, const double _Complex *x, const int *incx_ptr,
            double _Complex *y, const int *incy_ptr) {
    zaxpy_ref(*n_ptr, *alpha_ptr, x, *incx_ptr, y, *incy_ptr);
}

void cblas_zaxpy(int n, const double _Complex *alpha, const double _Complex *x, int incx, double _Complex *y,
                 int incy) {
    zaxpy_ref(n, *alpha, x, incx, y, incy);
}

