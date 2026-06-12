/* lacn2 - Reverse-communication 1-norm estimator */
#include <blas_reference.h>

static void fb_slacn2_copy(int n, const float *source, float *dest) {
    for (int i = 0; i < n; ++i) {
        dest[i] = source[i];
    }
}

static float fb_slacn2_norm1(int n, const float *x) {
    float sum = 0.0F;

    for (int i = 0; i < n; ++i) {
        sum += fabsf(x[i]);
    }
    return sum;
}

static void fb_slacn2_fill_uniform(int n, float *x) {
    const float value = 1.0F / (float)n;

    for (int i = 0; i < n; ++i) {
        x[i] = value;
    }
}

static void fb_slacn2_sign_vector(int n, const float *source, float *dest, int *isgn) {
    for (int i = 0; i < n; ++i) {
        if (source[i] >= 0.0F) {
            dest[i] = 1.0F;
            isgn[i] = 1;
        } else {
            dest[i] = -1.0F;
            isgn[i] = -1;
        }
    }
}

static int fb_slacn2_argmax(int n, const float *x) {
    int best = 0;
    float best_value = fabsf(x[0]);

    for (int i = 1; i < n; ++i) {
        const float candidate = fabsf(x[i]);

        if (candidate > best_value) {
            best_value = candidate;
            best = i;
        }
    }
    return best;
}

static void fb_slacn2_basis(int n, int index, float *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = 0.0F;
    }
    x[index] = 1.0F;
}

LAPACK_AUX FBR_EXPORT void slacn2_(int *n, float *v, float *x, int *isgn, float *est, int *kase, int *isave) {
    const int nn = (n != NULL) ? *n : 0;
    float candidate;
    int index;

    if (!n || !v || !x || !isgn || !est || !kase || !isave) {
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
        fb_slacn2_fill_uniform(nn, x);
        *est = 0.0F;
        *kase = 1;
        isave[0] = 1;
        isave[1] = 0;
        isave[2] = 0;
        return;
    }

    if (isave[0] == 1) {
        fb_slacn2_copy(nn, x, v);
        *est = fb_slacn2_norm1(nn, x);
        fb_slacn2_sign_vector(nn, v, x, isgn);
        *kase = 2;
        isave[0] = 2;
        return;
    }

    if (isave[0] == 2) {
        index = fb_slacn2_argmax(nn, x);
        fb_slacn2_basis(nn, index, x);
        *kase = 1;
        isave[0] = 3;
        isave[1] = index;
        return;
    }

    if (isave[0] == 3) {
        fb_slacn2_copy(nn, x, v);
        candidate = fb_slacn2_norm1(nn, x);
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