/* lacn2 - Reverse-communication 1-norm estimator */
#include "blas_complex.h"
#include <blas_reference.h>

static float fb_clacn2_abs1(float_complex value) {
    const float real_part = crealf(value);
    const float imag_part = cimagf(value);

    return sqrtf((real_part * real_part) + (imag_part * imag_part));
}

static float_complex fb_clacn2_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void fb_clacn2_copy(int n, const float_complex *source, float_complex *dest) {
    for (int i = 0; i < n; ++i) {
        dest[i] = source[i];
    }
}

static float fb_clacn2_norm1(int n, const float_complex *x) {
    float sum = 0.0F;

    for (int i = 0; i < n; ++i) {
        sum += fb_clacn2_abs1(x[i]);
    }
    return sum;
}

static void fb_clacn2_fill_uniform(int n, float_complex *x) {
    const float value = 1.0F / (float)n;

    for (int i = 0; i < n; ++i) {
        x[i] = fb_clacn2_make(value, 0.0F);
    }
}

static void fb_clacn2_sign_vector(int n, const float_complex *source, float_complex *dest) {
    for (int i = 0; i < n; ++i) {
        const float magnitude = fb_clacn2_abs1(source[i]);

        if (magnitude > 0.0F) {
            dest[i] = fb_clacn2_make(crealf(source[i]) / magnitude, cimagf(source[i]) / magnitude);
        } else {
            dest[i] = fb_clacn2_make(1.0F, 0.0F);
        }
    }
}

static int fb_clacn2_argmax(int n, const float_complex *x) {
    int best = 0;
    float best_value = fb_clacn2_abs1(x[0]);

    for (int i = 1; i < n; ++i) {
        const float candidate = fb_clacn2_abs1(x[i]);

        if (candidate > best_value) {
            best_value = candidate;
            best = i;
        }
    }
    return best;
}

static void fb_clacn2_basis(int n, int index, float_complex *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = fb_clacn2_make(0.0F, 0.0F);
    }
    x[index] = fb_clacn2_make(1.0F, 0.0F);
}

LAPACK_AUX FBR_EXPORT void clacn2_(int *n, float_complex *v, float_complex *x, float *est, int *kase, int *isave) {
    const int nn = (n != NULL) ? *n : 0;
    float candidate;
    int index;

    if (!n || !v || !x || !est || !kase || !isave) {
        return;
    }
    if (nn <= 0) {
        *est = 0.0F;
        *kase = 0;
        isave[0] = 0;
        isave[1] = 0;
        isave[2] = 0;
        return;
    }

    if (*kase == 0) {
        fb_clacn2_fill_uniform(nn, x);
        *est = 0.0F;
        *kase = 1;
        isave[0] = 1;
        isave[1] = 0;
        isave[2] = 0;
        return;
    }

    if (isave[0] == 1) {
        fb_clacn2_copy(nn, x, v);
        *est = fb_clacn2_norm1(nn, x);
        fb_clacn2_sign_vector(nn, v, x);
        *kase = 2;
        isave[0] = 2;
        return;
    }

    if (isave[0] == 2) {
        index = fb_clacn2_argmax(nn, x);
        fb_clacn2_basis(nn, index, x);
        *kase = 1;
        isave[0] = 3;
        isave[1] = index;
        return;
    }

    if (isave[0] == 3) {
        fb_clacn2_copy(nn, x, v);
        candidate = fb_clacn2_norm1(nn, x);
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
