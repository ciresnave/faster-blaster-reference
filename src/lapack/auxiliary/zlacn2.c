/* zlacn2 - Reverse-communication complex 1-norm estimator */
#include "blas_complex.h"
#include <blas_reference.h>
#include <stdint.h>

static double fb_zlacn2_abs1(double_complex value) {
    const double real_part = creal(value);
    const double imag_part = cimag(value);

    return sqrt((real_part * real_part) + (imag_part * imag_part));
}

static double_complex fb_zlacn2_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_zlacn2_copy(int n, const double_complex *source, double_complex *dest) {
    for (int i = 0; i < n; ++i) {
        dest[i] = source[i];
    }
}

static double fb_zlacn2_norm1(int n, const double_complex *x) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        sum += fb_zlacn2_abs1(x[i]);
    }
    return sum;
}

static void fb_zlacn2_fill_uniform(int n, double_complex *x) {
    const double value = 1.0 / (double)n;

    for (int i = 0; i < n; ++i) {
        x[i] = fb_zlacn2_make(value, 0.0);
    }
}

static void fb_zlacn2_sign_vector(int n, const double_complex *source, double_complex *dest) {
    for (int i = 0; i < n; ++i) {
        const double magnitude = fb_zlacn2_abs1(source[i]);

        if (magnitude > 0.0) {
            dest[i] = fb_zlacn2_make(creal(source[i]) / magnitude, cimag(source[i]) / magnitude);
        } else {
            dest[i] = fb_zlacn2_make(1.0, 0.0);
        }
    }
}

static int fb_zlacn2_argmax(int n, const double_complex *x) {
    int best = 0;
    double best_value = fb_zlacn2_abs1(x[0]);

    for (int i = 1; i < n; ++i) {
        const double candidate = fb_zlacn2_abs1(x[i]);

        if (candidate > best_value) {
            best_value = candidate;
            best = i;
        }
    }
    return best;
}

static void fb_zlacn2_basis(int n, int index, double_complex *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = fb_zlacn2_make(0.0, 0.0);
    }
    x[index] = fb_zlacn2_make(1.0, 0.0);
}

LAPACK_AUX FBR_EXPORT void zlacn2_(int *n, double_complex *v, double_complex *x, double *est, int *kase, int *isave) {
    const int nn = (n != NULL) ? *n : 0;
    double candidate;
    int index;

    if (!n || !v || !x || !est || !kase || !isave) {
        return;
    }
    if (nn <= 0) {
        *est = 0.0;
        *kase = 0;
        isave[0] = 0;
        isave[1] = 0;
        isave[2] = 0;
        return;
    }

    if (*kase == 0) {
        fb_zlacn2_fill_uniform(nn, x);
        *est = 0.0;
        *kase = 1;
        isave[0] = 1;
        isave[1] = 0;
        isave[2] = 0;
        return;
    }

    if (isave[0] == 1) {
        fb_zlacn2_copy(nn, x, v);
        *est = fb_zlacn2_norm1(nn, x);
        fb_zlacn2_sign_vector(nn, v, x);
        *kase = 2;
        isave[0] = 2;
        return;
    }

    if (isave[0] == 2) {
        index = fb_zlacn2_argmax(nn, x);
        fb_zlacn2_basis(nn, index, x);
        *kase = 1;
        isave[0] = 3;
        isave[1] = index;
        return;
    }

    if (isave[0] == 3) {
        fb_zlacn2_copy(nn, x, v);
        candidate = fb_zlacn2_norm1(nn, x);
        if (candidate > *est) {
            *est = candidate;
        }
        *kase = 0;
        isave[0] = 0;
        return;
    }

    *kase = 0;
    isave[0] = 0;
}
