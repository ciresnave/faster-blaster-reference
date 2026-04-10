#include <blas_reference.h>

static float fb_absf(float value) {
    return value < 0.0F ? -value : value;
}

LAPACK_AUX FBR_EXPORT void slarra_(const int *n, const float *d, float *e, float *e2, int *spltpnt, const float *rtol1,
                                   const float *rtol2) {
    int size = *n;

    *spltpnt = size;
    if (size <= 1) {
        return;
    }

    for (int i = 0; i < size - 1; ++i) {
        float threshold = (*rtol1 * fb_absf(d[i])) + (*rtol2 * fb_absf(d[i + 1]));
        if (fb_absf(e[i]) <= threshold || e2[i] <= threshold * threshold) {
            e[i] = 0.0F;
            e2[i] = 0.0F;
            *spltpnt = i + 1;
            return;
        }
    }
}
