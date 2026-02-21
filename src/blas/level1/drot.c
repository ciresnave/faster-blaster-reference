/**
 * @file drot.c
 * @brief Reference implementation of DROT (Double precision Givens rotation)
 *
 * DROT: apply plane rotation
 *   x_i := c * x_i + s * y_i
 *   y_i := c * y_i - s * x_i
 */

#include <blas_reference.h>

/**
 * Double precision apply plane rotation (reference implementation)
 */
BLAS_L1_KERNEL
void drot_ref(int n, double *x, int incx, double *y, int incy, double c, double s) {
    if (n <= 0) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            double temp = c * x[i] + s * y[i];
            y[i] = c * y[i] - s * x[i];
            x[i] = temp;
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            double temp = c * x[ix] + s * y[iy];
            y[iy] = c * y[iy] - s * x[ix];
            x[ix] = temp;
            ix += incx;
            iy += incy;
        }
    }
}

/**
 * Fortran-style wrapper for DROT
 * Parameters: all by reference
 */
void drot_(const int *n_ptr, double *x, const int *incx_ptr, double *y, const int *incy_ptr, 
          const double *c_ptr, const double *s_ptr) {
    drot_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr, *c_ptr, *s_ptr);
}

/**
 * CBLAS-style wrapper for DROT
 * Parameters: by value
 */
void cblas_drot(const int n, double *x, const int incx, double *y, const int incy,
               const double c, const double s) {
    drot_ref(n, x, incx, y, incy, c, s);}