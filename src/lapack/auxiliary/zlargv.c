#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void zlartg_(double _Complex *, double _Complex *, double *, double _Complex *, double _Complex *);

LAPACK_AUX FBR_EXPORT void zlargv_(const int *n, double _Complex *x, const int *incx, double _Complex *y,
                                   const int *incy, double *c, double _Complex *s, const int *incc) {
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
        double _Complex r;
        zlartg_(&x[ix], &y[iy], &c[ic], &s[ic], &r);
        x[ix] = r;
        ix += *incx;
        iy += *incy;
        ic += *incc;
    }
}
