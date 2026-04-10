#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/* DORGR2 - Generate real orthogonal matrix from RQ reflectors (unblocked). */
LAPACK_KERNEL FBR_EXPORT void dorgr2_(int *m, int *n, int *k, double *a, int *lda,
    const double *tau, double *work, int *info) {
    double *q;
    double *reflectors;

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

    q = (double *)malloc((size_t)m_val * (size_t)n_val * sizeof(double));
    reflectors = (double *)malloc((size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(double));
    if (!q || !reflectors) {
        free(q);
        free(reflectors);
        *info = -7;
        return;
    }

    memset(q, 0, (size_t)m_val * (size_t)n_val * sizeof(double));
    memset(reflectors, 0, (size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(double));

    for (int l = 0; l < k_val; l++) {
        int row = m_val - k_val + l;
        int col = n_val - k_val + l;
        reflectors[l * n_val + col] = 1.0;
        for (int j = 0; j < col; j++) {
            reflectors[l * n_val + j] = a[row + j * lda_val];
        }
    }

    for (int i = 0; i < m_val; i++) {
        q[i * n_val + (n_val - m_val + i)] = 1.0;
    }

    for (int l = 0; l < k_val; l++) {
        int col = n_val - k_val + l;
        if (tau[l] == 0.0) {
            continue;
        }

        for (int i = 0; i < m_val; i++) {
            double dot = q[i * n_val + col];
            for (int j = 0; j < col; j++) {
                dot += q[i * n_val + j] * reflectors[l * n_val + j];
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
