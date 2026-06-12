#include <blas_reference.h>
/* CUNGQR - Generate unitary matrix from QR factorization (blocked). */
LAPACK_KERNEL FBR_EXPORT void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                                      float _Complex *work, int *lwork, int *info) {
    int i, j, l;
    int min_lwork;

    *info = 0;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0 || *n > *m) {
        *info = -2;
        return;
    }
    if (*k < 0 || *k > *n) {
        *info = -3;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -5;
        return;
    }

    min_lwork = (*n > 1 ? *n : 1);
    if (*lwork == -1) {
        work[0] = (float)min_lwork + 0.0f * _Complex_I;
        return;
    }
    if (*lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (*m == 0 || *n == 0) {
        return;
    }

    for (j = *k; j < *n; ++j) {
        for (i = 0; i < *m; ++i) {
            a[i + j * *lda] = (i == j) ? (1.0f + 0.0f * _Complex_I) : (0.0f + 0.0f * _Complex_I);
        }
    }

    for (l = *k - 1; l >= 0; --l) {
        for (i = 0; i < l; ++i) {
            a[i + l * *lda] = 0.0f + 0.0f * _Complex_I;
        }

        a[l + l * *lda] = 1.0f + 0.0f * _Complex_I;

        if (crealf(tau[l]) == 0.0f && cimagf(tau[l]) == 0.0f) {
            continue;
        }

        for (j = l + 1; j < *n; ++j) {
            float _Complex dot = a[l + j * *lda];
            for (i = l + 1; i < *m; ++i) {
                dot += conjf(a[i + l * *lda]) * a[i + j * *lda];
            }
            dot *= tau[l];
            a[l + j * *lda] -= dot;
            for (i = l + 1; i < *m; ++i) {
                a[i + j * *lda] -= a[i + l * *lda] * dot;
            }
        }

        a[l + l * *lda] = (1.0f + 0.0f * _Complex_I) - tau[l];
        for (i = l + 1; i < *m; ++i) {
            a[i + l * *lda] *= -tau[l];
        }
    }
}
