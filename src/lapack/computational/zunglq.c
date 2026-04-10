#include <blas_reference.h>
#include <stdlib.h>
/* ZUNGLQ - Generate unitary matrix from LQ factorization (blocked, double). */
LAPACK_KERNEL FBR_EXPORT void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    double _Complex *reflectors;
    if (!m || !n || !k || !lda || !info) {
        return;
    }
    int m_val = *m, n_val = *n, k_val = *k, lda_val = *lda;
    *info = 0;
    if (m_val < 0) {
        *info = -1;
        return;
    }
    if (n_val < 0 || n_val < m_val) {
        *info = -2;
        return;
    }
    if (k_val < 0 || k_val > m_val) {
        *info = -3;
        return;
    }
    if (lda_val < ((m_val > 0) ? m_val : 1)) {
        *info = -5;
        return;
    }
    if (work && lwork && *lwork == -1) {
        work[0] = (1.0 + 0.0 * _Complex_I);
        return;
    }
    if (!a || !tau) {
        return;
    }

    reflectors = (double _Complex *)malloc((size_t)(k_val > 0 ? k_val : 1) * (size_t)(n_val > 0 ? n_val : 1) *
                                           sizeof(double _Complex));
    if (!reflectors) {
        *info = -7;
        return;
    }
    for (int idx = 0; idx < (k_val > 0 ? k_val : 1) * (n_val > 0 ? n_val : 1); idx++) {
        reflectors[idx] = (0.0 + 0.0 * _Complex_I);
    }
    for (int l = 0; l < k_val; l++) {
        reflectors[l * n_val + l] = (1.0 + 0.0 * _Complex_I);
        for (int j = l + 1; j < n_val; j++) {
            reflectors[l * n_val + j] = a[l + j * lda_val];
        }
    }
    for (int j = 0; j < n_val; j++)
        for (int i = 0; i < m_val; i++)
            a[i + j * lda_val] = (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);

    for (int l = k_val - 1; l >= 0; l--) {
        if (tau[l] == (0.0 + 0.0 * _Complex_I)) {
            continue;
        }
        for (int i = 0; i < m_val; i++) {
            double _Complex dot = a[i + l * lda_val];
            for (int j = l + 1; j < n_val; j++) {
                dot += a[i + j * lda_val] * conj(reflectors[l * n_val + j]);
            }
            dot *= tau[l];
            a[i + l * lda_val] -= dot;
            for (int j = l + 1; j < n_val; j++) {
                a[i + j * lda_val] -= dot * reflectors[l * n_val + j];
            }
        }
    }

    free(reflectors);
}
