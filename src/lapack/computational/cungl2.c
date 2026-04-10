#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/* CUNGL2 - Generate unitary matrix from LQ reflectors (unblocked). */
LAPACK_KERNEL FBR_EXPORT void cungl2_(int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *info) {
    float _Complex *reflectors;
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

    reflectors = (float _Complex *)malloc((size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(float _Complex));
    if (!reflectors) {
        *info = -7;
        return;
    }

    memset(reflectors, 0, (size_t)(k_val > 0 ? k_val : 1) * (size_t)n_val * sizeof(float _Complex));
    for (int l = 0; l < k_val; l++) {
        reflectors[l * n_val + l] = (1.0F + 0.0F * _Complex_I);
        for (int j = l + 1; j < n_val; j++) {
            reflectors[l * n_val + j] = a[l + j * lda_val];
        }
    }

    for (int j = 0; j < n_val; j++) {
        for (int i = 0; i < m_val; i++) {
            a[i + j * lda_val] = (i == j) ? (1.0F + 0.0F * _Complex_I) : (0.0F + 0.0F * _Complex_I);
        }
    }

    for (int l = k_val - 1; l >= 0; l--) {
        if (tau[l] == (0.0F + 0.0F * _Complex_I)) {
            continue;
        }
        for (int i = 0; i < m_val; i++) {
            float _Complex dot = a[i + l * lda_val];
            for (int j = l + 1; j < n_val; j++) {
                dot += a[i + j * lda_val] * conjf(reflectors[l * n_val + j]);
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
