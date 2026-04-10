#include <blas_reference.h>

static double fb_absd(double value) {
    return value < 0.0 ? -value : value;
}

LAPACK_AUX FBR_EXPORT void dlarra_(const int *n, const double *d, double *e, double *e2, int *spltpnt,
                                   const double *rtol1, const double *rtol2) {
    int size = *n;

    *spltpnt = size;
    if (size <= 1) {
        return;
    }

    for (int i = 0; i < size - 1; ++i) {
        double threshold = (*rtol1 * fb_absd(d[i])) + (*rtol2 * fb_absd(d[i + 1]));
        if (fb_absd(e[i]) <= threshold || e2[i] <= threshold * threshold) {
            e[i] = 0.0;
            e2[i] = 0.0;
            *spltpnt = i + 1;
            return;
        }
    }
}
