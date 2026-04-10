#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/* DORGL2 - Generate real orthogonal matrix from LQ reflectors (unblocked). */
LAPACK_KERNEL FBR_EXPORT void dorgl2_(int *m, int *n, int *k, double *a, int *lda,
    const double *tau, double *work, int *info) {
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
    if (m_val == 0 || n_val == 0) {
        return;
    }
    if (!a || (k_val > 0 && !tau)) {
        return;
    }

    reflectors = (double *)malloc((size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(double));
    if (!reflectors) {
        *info = -7;
        return;
    }

    memset(reflectors, 0, (size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(double));
    for (int l = 0; l < k_val; l++) {
        reflectors[l * n_val + l] = 1.0;
        for (int j = l + 1; j < n_val; j++) {
            reflectors[l * n_val + j] = a[l + j * lda_val];
        }
    }

    for (int j = 0; j < n_val; j++) {
        for (int i = 0; i < m_val; i++) {
            a[i + j * lda_val] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (int l = k_val - 1; l >= 0; l--) {
        if (tau[l] == 0.0) {
            continue;
        }
        for (int i = 0; i < m_val; i++) {
            double dot = a[i + l * lda_val];
            for (int j = l + 1; j < n_val; j++) {
                dot += a[i + j * lda_val] * reflectors[l * n_val + j];
            }
            dot *= tau[l];
            a[i + l * lda_val] -= dot;
            for (int j = l + 1; j < n_val; j++) {
                a[i + j * lda_val] -= dot * reflectors[l * n_val + j];
            }
        }
    }

    free(reflectors);
    (void)work;
}
