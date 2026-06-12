/* lacn2 - Reverse-communication 1-norm estimator */
#include <blas_reference.h>

static void fb_dlacn2_copy(int n, const double *source, double *dest) {
    for (int i = 0; i < n; ++i) {
        dest[i] = source[i];
    }
}

static double fb_dlacn2_norm1(int n, const double *x) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        sum += fabs(x[i]);
    }
    return sum;
}

static void fb_dlacn2_fill_uniform(int n, double *x) {
    const double value = 1.0 / (double)n;

    for (int i = 0; i < n; ++i) {
        x[i] = value;
    }
}

static void fb_dlacn2_sign_vector(int n, const double *source, double *dest, int *isgn) {
    for (int i = 0; i < n; ++i) {
        if (source[i] >= 0.0) {
            dest[i] = 1.0;
            isgn[i] = 1;
        } else {
            dest[i] = -1.0;
            isgn[i] = -1;
        }
    }
}

static int fb_dlacn2_argmax(int n, const double *x) {
    int best = 0;
    double best_value = fabs(x[0]);

    for (int i = 1; i < n; ++i) {
        const double candidate = fabs(x[i]);

        if (candidate > best_value) {
            best_value = candidate;
            best = i;
        }
    }
    return best;
}

static void fb_dlacn2_basis(int n, int index, double *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = 0.0;
    }
    x[index] = 1.0;
}

LAPACK_AUX FBR_EXPORT void dlacn2_(int *n, double *v, double *x, int *isgn, double *est, int *kase, int *isave) {
    const int nn = (n != NULL) ? *n : 0;
    double candidate;
    int index;

    if (!n || !v || !x || !isgn || !est || !kase || !isave) {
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
        fb_dlacn2_fill_uniform(nn, x);
        *est = 0.0;
        *kase = 1;
        isave[0] = 1;
        isave[1] = 0;
        isave[2] = 0;
        return;
    }

    if (isave[0] == 1) {
        fb_dlacn2_copy(nn, x, v);
        *est = fb_dlacn2_norm1(nn, x);
        fb_dlacn2_sign_vector(nn, v, x, isgn);
        *kase = 2;
        isave[0] = 2;
        return;
    }

    if (isave[0] == 2) {
        index = fb_dlacn2_argmax(nn, x);
        fb_dlacn2_basis(nn, index, x);
        *kase = 1;
        isave[0] = 3;
        isave[1] = index;
        return;
    }

    if (isave[0] == 3) {
        fb_dlacn2_copy(nn, x, v);
        candidate = fb_dlacn2_norm1(nn, x);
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