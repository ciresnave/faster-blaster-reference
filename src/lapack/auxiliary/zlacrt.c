#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlacrt_(int *n, double _Complex *cx, int *incx, double _Complex *cy, int *incy,
                                   double _Complex *c, double _Complex *s) {
    int nn = *n;
    if (nn <= 0)
        return;

    int incxv = *incx;
    int incyv = *incy;

    if (incxv == 1 && incyv == 1) {
        for (int i = 0; i < nn; i++) {
            double _Complex ctemp = (*c) * cx[i] + (*s) * cy[i];
            cy[i] = (*c) * cy[i] - (*s) * cx[i];
            cx[i] = ctemp;
        }
        return;
    }

    int ix = 0;
    int iy = 0;
    if (incxv < 0)
        ix = (1 - nn) * incxv;
    if (incyv < 0)
        iy = (1 - nn) * incyv;

    for (int i = 0; i < nn; i++) {
        double _Complex ctemp = (*c) * cx[ix] + (*s) * cy[iy];
        cy[iy] = (*c) * cy[iy] - (*s) * cx[ix];
        cx[ix] = ctemp;
        ix += incxv;
        iy += incyv;
    }
}
