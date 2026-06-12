#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void zlartg_(const double _Complex *, const double _Complex *, double *, double _Complex *, double _Complex *);

LAPACK_AUX FBR_EXPORT void zlargv_(const int *n, double _Complex *x, const int *incx, double _Complex *y,
                                   const int *incy, double *c, const int *incc) {
    int ix = 0;
    int iy = 0;
    int ic = 0;

    if (n == NULL || incx == NULL || incy == NULL || incc == NULL) {
        return;
    }

    if (*n <= 0 || x == NULL || y == NULL || c == NULL) {
        return;
    }

    for (int i = 0; i < *n; i++) {
        const double _Complex x_value = x[ix];
        const double _Complex y_value = y[iy];
        double _Complex r = 0.0;
        double _Complex s_value = 0.0;

        zlartg_(&x_value, &y_value, &c[ic], &s_value, &r);
        x[ix] = r;
        y[iy] = s_value;
        ix += *incx;
        iy += *incy;
        ic += *incc;
    }
}
