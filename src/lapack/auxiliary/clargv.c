#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void clartg_(float _Complex *, float _Complex *, float *, float _Complex *, float _Complex *);

LAPACK_AUX FBR_EXPORT void clargv_(const int *n, float _Complex *x, const int *incx, float _Complex *y, const int *incy,
                                   float *c, float _Complex *s, const int *incc) {
    int ix = 0;
    int iy = 0;
    int ic = 0;

    if (n == NULL || incx == NULL || incy == NULL || incc == NULL) {
        return;
    }

    if (*n <= 0 || x == NULL || y == NULL || c == NULL || s == NULL) {
        return;
    }

    for (int i = 0; i < *n; i++) {
        float _Complex r;
        clartg_(&x[ix], &y[iy], &c[ic], &s[ic], &r);
        x[ix] = r;
        ix += *incx;
        iy += *incy;
        ic += *incc;
    }
}
