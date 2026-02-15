#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* crot - Apply plane rotation (complex single) */
BLAS_L1_KERNEL
static inline void crot_ref(int n, float_complex *cx, int incx, float_complex *cy, int incy, float c, float_complex s) {
    int i, ix, iy;
    float_complex temp;
    if (n <= 0)
        return;
    if (incx == 1 && incy == 1) {
        for (i = 0; i < n; i++) {
            temp = c * cx[i] + s * cy[i];
            cy[i] = c * cy[i] - (__real__(s) - __imag__(s) * 1.0fi) * cx[i];
            cx[i] = temp;
        }
    } else {
        ix = (incx > 0) ? 0 : (1 - n) * incx;
        iy = (incy > 0) ? 0 : (1 - n) * incy;
        for (i = 0; i < n; i++) {
            temp = c * cx[ix] + s * cy[iy];
            cy[iy] = c * cy[iy] - (__real__(s) - __imag__(s) * 1.0fi) * cx[ix];
            cx[ix] = temp;
            ix += incx;
            iy += incy;
        }
    }
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
void crot_(const int *n_ptr, float_complex *cx, const int *incx_ptr, float_complex *cy, const int *incy_ptr, const float *c_ptr, const float_complex *s_ptr) {
    crot_ref(*n_ptr, cx, *incx_ptr, cy, *incy_ptr, *c_ptr, *s_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
void cblas_crot(int n, float_complex *cx, int incx, float_complex *cy, int incy, float c, float_complex s) {
    crot_ref(n, cx, incx, cy, incy, c, s);
}
