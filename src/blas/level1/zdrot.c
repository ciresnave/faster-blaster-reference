#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* zdrot - Apply real plane rotation to complex vectors (double) */

BLAS_L1_KERNEL
static inline void zdrot_ref(int n, double_complex *zx, int incx, double_complex *zy, int incy, double c, double s) {
    int i, ix, iy;
    double_complex temp;
    if (n <= 0)
        return;
    if (incx == 1 && incy == 1) {
        for (i = 0; i < n; i++) {
            temp = c * zx[i] + s * zy[i];
            zy[i] = c * zy[i] - s * zx[i];
            zx[i] = temp;
        }
    } else {
        ix = (incx > 0) ? 0 : (1 - n) * incx;
        iy = (incy > 0) ? 0 : (1 - n) * incy;
        for (i = 0; i < n; i++) {
            temp = c * zx[ix] + s * zy[iy];
            zy[iy] = c * zy[iy] - s * zx[ix];
            zx[ix] = temp;
            ix += incx;
            iy += incy;
        }
    }
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
void zdrot_(const int *n_ptr, double_complex *zx, const int *incx_ptr, double_complex *zy, const int *incy_ptr, const double *c_ptr, const double *s_ptr) {
    zdrot_ref(*n_ptr, zx, *incx_ptr, zy, *incy_ptr, *c_ptr, *s_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
void cblas_zdrot(int n, double_complex *zx, int incx, double_complex *zy, int incy, double c, double s) {
    zdrot_ref(n, zx, incx, zy, incy, c, s);
}
