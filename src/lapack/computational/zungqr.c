#include <blas_reference.h>
/* ZUNGQR - Generate unitary matrix from QR factorization (blocked, double). */
LAPACK_KERNEL FBR_EXPORT void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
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
        work[0] = (double)min_lwork + 0.0 * _Complex_I;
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
            a[i + j * *lda] = (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        }
    }

    for (l = *k - 1; l >= 0; --l) {
        for (i = 0; i < l; ++i) {
            a[i + l * *lda] = 0.0 + 0.0 * _Complex_I;
        }

        a[l + l * *lda] = 1.0 + 0.0 * _Complex_I;

        if (creal(tau[l]) == 0.0 && cimag(tau[l]) == 0.0) {
            continue;
        }

        for (j = l + 1; j < *n; ++j) {
            double _Complex dot = a[l + j * *lda];
            for (i = l + 1; i < *m; ++i) {
                dot += conj(a[i + l * *lda]) * a[i + j * *lda];
            }
            dot *= tau[l];
            a[l + j * *lda] -= dot;
            for (i = l + 1; i < *m; ++i) {
                a[i + j * *lda] -= a[i + l * *lda] * dot;
            }
        }

        a[l + l * *lda] = (1.0 + 0.0 * _Complex_I) - tau[l];
        for (i = l + 1; i < *m; ++i) {
            a[i + l * *lda] *= -tau[l];
        }
    }
}
