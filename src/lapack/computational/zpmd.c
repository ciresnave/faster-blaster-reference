/* zpmd - Parallel multisection distance estimate (complex double). */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zpmd_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *dist,
                                    int *info) {
    double vl;
    double vu;

    *info = 0;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*incx <= 0) {
        *info = -3;
        return;
    }
    if (*incy <= 0) {
        *info = -5;
        return;
    }

    if (*n == 0) {
        *dist = 0.0;
        return;
    }

    vl = creal(x[0]);
    vu = creal(x[0]);

    for (int i = 0; i < *n; ++i) {
        double xi = creal(x[i * (*incx)]);
        double yi = (i < (*n - 1)) ? cabs(y[i * (*incy)]) : 0.0;
        double lower = xi - yi;
        double upper = xi + yi;

        if (lower < vl) {
            vl = lower;
        }
        if (upper > vu) {
            vu = upper;
        }
    }

    *dist = vu - vl;
}
