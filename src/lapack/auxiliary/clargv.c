#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void clartg_(const float _Complex *, const float _Complex *, float *, float _Complex *, float _Complex *);

LAPACK_AUX FBR_EXPORT void clargv_(const int *n, float _Complex *x, const int *incx, float _Complex *y,
                                   const int *incy, float *c, const int *incc) {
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
        const float _Complex x_value = x[ix];
        const float _Complex y_value = y[iy];
        float _Complex r = 0.0F;
        float _Complex s_value = 0.0F;

        clartg_(&x_value, &y_value, &c[ic], &s_value, &r);
        x[ix] = r;
        y[iy] = s_value;
        ix += *incx;
        iy += *incy;
        ic += *incc;
    }
}
