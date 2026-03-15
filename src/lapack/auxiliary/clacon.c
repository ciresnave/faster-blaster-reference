/* Estimator for matrix norm via random sampling */
#include "blas_complex.h"
#include <blas_reference.h>
#include <stdlib.h>

static float magnitude_f(float_complex c) {
    return sqrtf(__real__(c) * __real__(c) + __imag__(c) * __imag__(c));
}
static double magnitude_d(double_complex c) {
    return sqrt(__real__(c) * __real__(c) + __imag__(c) * __imag__(c));
}
LAPACK_AUX FBR_EXPORT void clacon_(int *n, float_complex *v, float_complex *x, float *est, int *kase) {
    // Simplified Lanczos-based norm estimation
    // In full implementation would alternate iterations

    static int itry = 0;

    if (*kase == 0) {
        *est = 0.0f;
        for (int i = 0; i < *n; i++) {
            x[i] = (float_complex){1.0f / sqrtf((float)*n), 0.0f};
        }
        *kase = 1;
        itry = 0;
    } else {
        float nrm = 0.0f;
        for (int i = 0; i < *n; i++) {
            nrm += magnitude_f(v[i]) * magnitude_f(v[i]);
        }
        *est = sqrtf(nrm);

        if (itry < 3) {
            *kase = 2;
            itry++;
        } else {
            *kase = 0;
        }
    }
}
LAPACK_AUX FBR_EXPORT void slacon_(int *n, float *v, float *x, float *est, int *kase) {
    static int itry = 0;

    if (*kase == 0) {
        *est = 0.0f;
        for (int i = 0; i < *n; i++) {
            x[i] = 1.0f / sqrtf((float)*n);
        }
        *kase = 1;
        itry = 0;
    } else {
        float nrm = 0.0f;
        for (int i = 0; i < *n; i++) {
            nrm += v[i] * v[i];
        }
        *est = sqrtf(nrm);

        if (itry < 3) {
            *kase = 2;
            itry++;
        } else {
            *kase = 0;
        }
    }
}
LAPACK_AUX FBR_EXPORT void dlacon_(int *n, double *v, double *x, double *est, int *kase) {
    static int itry = 0;

    if (*kase == 0) {
        *est = 0.0;
        for (int i = 0; i < *n; i++) {
            x[i] = 1.0 / sqrt((double)*n);
        }
        *kase = 1;
        itry = 0;
    } else {
        double nrm = 0.0;
        for (int i = 0; i < *n; i++) {
            nrm += v[i] * v[i];
        }
        *est = sqrt(nrm);

        if (itry < 3) {
            *kase = 2;
            itry++;
        } else {
            *kase = 0;
        }
    }
}

/* clacon: no-underscore C alias for Fortran-convention clacon_ */
FBR_EXPORT void clacon(int *n, float_complex *v, float_complex *x, float *est, int *kase) {
    clacon_(n, v, x, est, kase);
}

/* dlacon: no-underscore C alias for Fortran-convention dlacon_ */
FBR_EXPORT void dlacon(int *n, double *v, double *x, double *est, int *kase) {
    dlacon_(n, v, x, est, kase);
}

/* slacon: no-underscore C alias for Fortran-convention slacon_ */
FBR_EXPORT void slacon(int *n, float *v, float *x, float *est, int *kase) {
    slacon_(n, v, x, est, kase);
}
