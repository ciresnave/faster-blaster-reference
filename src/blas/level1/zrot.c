#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* zrot - Apply plane rotation (complex double) */
BLAS_L1_KERNEL
void zrot_(int *n, double_complex *zx, int *incx, double_complex *zy, int *incy, double *c, double_complex *s) {
    int i, ix, iy;
    double_complex temp;
    if (*n <= 0)
        return;
    if (*incx == 1 && *incy == 1) {
        for (i = 0; i < *n; i++) {
            temp = (*c) * zx[i] + (*s) * zy[i];
            zy[i] = (*c) * zy[i] - (__real__(*s) - __imag__(*s) * 1.0i) * zx[i];
            zx[i] = temp;
        }
    } else {
        ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        for (i = 0; i < *n; i++) {
            temp = (*c) * zx[ix] + (*s) * zy[iy];
            zy[iy] = (*c) * zy[iy] - (__real__(*s) - __imag__(*s) * 1.0i) * zx[ix];
            zx[ix] = temp;
            ix += *incx;
            iy += *incy;
        }
    }
}
