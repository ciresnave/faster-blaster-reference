#include <blas_reference.h>

/* SGELQ2 - Unblocked LQ factorization (single precision). */
LAPACK_KERNEL FBR_EXPORT void sgelq2_(int *m, int *n, float *A, int *lda, float *tau,
    float *work, int *info) {
    if (!m || !n || !lda || !info) {
        return;
    }

    int m_val = *m;
    int n_val = *n;
    int lda_val = *lda;
    *info = 0;
    if (m_val < 0) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((m_val > 0) ? m_val : 1)) {
        *info = -4;
        return;
    }
    if (m_val == 0 || n_val == 0) {
        return;
    }

    int minmn = (m_val < n_val) ? m_val : n_val;
    if (!A || (minmn > 0 && !tau)) {
        return;
    }

    for (int k = 0; k < minmn; k++) {
        float alpha = A[k + k*lda_val];
        float norm = 0.0f;
        for (int j = k + 1; j < n_val; j++) norm += A[k + j*lda_val] * A[k + j*lda_val];
        norm = sqrtf(norm);

        if (norm == 0.0f && alpha >= 0.0f) { tau[k] = 0.0f; continue; }

        float sigma = (alpha < 0.0f) ? sqrtf(alpha*alpha + norm*norm)
                                     : -sqrtf(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int j = k + 1; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        for (int i = k + 1; i < m_val; i++) {
            float beta = A[i + k*lda_val];
            for (int j = k + 1; j < n_val; j++) beta += A[i + j*lda_val] * A[k + j*lda_val];
            beta *= tau[k];
            A[i + k*lda_val] -= beta;
            for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= beta * A[k + j*lda_val];
        }
    }
    (void)work;
}
