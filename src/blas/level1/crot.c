#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* crot - Apply plane rotation (complex single)
   cx(i) := c * cx(i) + s * cy(i)
   cy(i) := c * cy(i) - conjf(s) * cx(i)
   c is real, s is complex */

static inline float _Complex conjf_manual(float _Complex z) {
    float _Complex r;
    __real__(r) = __real__(z);
    __imag__(r) = -__imag__(z);
    return r;
}

/* CBLAS wrapper: modern pass-by-value convention */
FBR_EXPORT void cblas_crot(int n, float_complex *cx, int incx, float_complex *cy, int incy, float c, float_complex s) {
    if (n <= 0)
        return;
    float _Complex conjs = conjf_manual(s);
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            float _Complex temp = c * cx[i] + s * cy[i];
            cy[i] = c * cy[i] - conjs * cx[i];
            cx[i] = temp;
        }
    } else {
        int ix = (incx > 0) ? 0 : (1 - n) * incx;
        int iy = (incy > 0) ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++) {
            float _Complex temp = c * cx[ix] + s * cy[iy];
            cy[iy] = c * cy[iy] - conjs * cx[ix];
            cx[ix] = temp;
            ix += incx;
            iy += incy;
        }
    }
}

FBR_EXPORT void crot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c, const float _Complex *s) {
    if (*n <= 0) return;
    cblas_crot(*n, cx, *incx, cy, *incy, *c, *s);
}
