/* cpmd - Parallel multisection distance estimate (complex float). */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cpmd_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *dist,
                                    int *info) {
    float vl;
    float vu;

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
        *dist = 0.0F;
        return;
    }

    vl = crealf(x[0]);
    vu = crealf(x[0]);

    for (int i = 0; i < *n; ++i) {
        float xi = crealf(x[i * (*incx)]);
        float yi = (i < (*n - 1)) ? cabsf(y[i * (*incy)]) : 0.0F;
        float lower = xi - yi;
        float upper = xi + yi;

        if (lower < vl) {
            vl = lower;
        }
        if (upper > vu) {
            vu = upper;
        }
    }

    *dist = vu - vl;
}
