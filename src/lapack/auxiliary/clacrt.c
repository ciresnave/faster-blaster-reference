#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clacrt_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c,
                        float _Complex *s) {
    int nn = *n, ix = 0, iy = 0;
    int incxv = *incx, incyv = *incy;

    for (int i = 0; i < nn; i++) {
        float _Complex ctemp = (*c) * cx[ix] + (*s) * cy[iy];
        cy[iy] = (*c) * cy[iy] - (*s) * cx[ix];
        cx[ix] = ctemp;
        ix += incxv;
        iy += incyv;
    }
}

/* clacrt: no-underscore C alias for Fortran-convention clacrt_ */
FBR_EXPORT void clacrt(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c,
                        float _Complex *s) {
    clacrt_(n, cx, incx, cy, incy, c, s);
}
