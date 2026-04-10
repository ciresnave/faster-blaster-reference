#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/* ZUNGR2 - Generate unitary matrix from RQ factorization (unblocked, double). */
LAPACK_KERNEL FBR_EXPORT void zungr2_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *info) {
    double _Complex *q;
    double _Complex *reflectors;

    if (!m || !n || !k || !lda || !info) {
        return;
    }

    int m_val = *m;
    int n_val = *n;
    int k_val = *k;
    int lda_val = *lda;
    *info = 0;
    if (m_val < 0) {
        *info = -1;
        return;
    }
    if (n_val < m_val) {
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
    if (m_val == 0 || n_val == 0) {
        return;
    }
    if (!a || (k_val > 0 && !tau)) {
        return;
    }

    q = (double _Complex *)malloc((size_t)m_val * (size_t)n_val * sizeof(double _Complex));
    reflectors = (double _Complex *)malloc((size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(double _Complex));
    if (!q || !reflectors) {
        free(q);
        free(reflectors);
        *info = -7;
        return;
    }

    memset(q, 0, (size_t)m_val * (size_t)n_val * sizeof(double _Complex));
    memset(reflectors, 0, (size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(double _Complex));

    for (int l = 0; l < k_val; l++) {
        int row = m_val - k_val + l;
        int col = n_val - k_val + l;
        reflectors[l * n_val + col] = (1.0 + 0.0 * _Complex_I);
        for (int j = 0; j < col; j++) {
            reflectors[l * n_val + j] = a[row + j * lda_val];
        }
    }

    for (int i = 0; i < m_val; i++) {
        q[i * n_val + (n_val - m_val + i)] = (1.0 + 0.0 * _Complex_I);
    }

    for (int l = 0; l < k_val; l++) {
        int col = n_val - k_val + l;
        if (tau[l] == (0.0 + 0.0 * _Complex_I)) {
            continue;
        }

        for (int i = 0; i < m_val; i++) {
            double _Complex dot = q[i * n_val + col];
            for (int j = 0; j < col; j++) {
                dot += q[i * n_val + j] * conj(reflectors[l * n_val + j]);
            }
            dot *= tau[l];

            q[i * n_val + col] -= dot;
            for (int j = 0; j < col; j++) {
                q[i * n_val + j] -= dot * reflectors[l * n_val + j];
            }
        }
    }

    for (int j = 0; j < n_val; j++) {
        for (int i = 0; i < m_val; i++) {
            a[i + j * lda_val] = q[i * n_val + j];
        }
    }

    free(q);
    free(reflectors);
    (void)work;
}
