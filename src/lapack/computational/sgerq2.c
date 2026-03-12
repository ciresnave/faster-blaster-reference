#include <blas_reference.h>

/* SGERQ2 - Unblocked RQ factorization (single precision). */
LAPACK_KERNEL FBR_EXPORT void sgerq2_(int *m, int *n, float *A, int *lda, float *tau,
    float *work, int *info) {
    int m_val = *m, n_val = *n, lda_val = *lda;
    int minmn = (m_val < n_val) ? m_val : n_val;
    *info = 0;
    if (m_val <= 0 || n_val <= 0) return;

    for (int k = minmn - 1; k >= 0; k--) {
        int row = m_val - minmn + k;
        int col = n_val - minmn + k;
        float alpha = A[row + col*lda_val];
        float norm = 0.0f;
        for (int j = 0; j < col; j++) norm += A[row + j*lda_val] * A[row + j*lda_val];
        norm = sqrtf(norm);

        if (norm == 0.0f && alpha >= 0.0f) { tau[k] = 0.0f; continue; }

        float sigma = (alpha < 0.0f) ? sqrtf(alpha*alpha + norm*norm)
                                     : -sqrtf(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int j = 0; j < col; j++) A[row + j*lda_val] *= inv;
        A[row + col*lda_val] = sigma;

        for (int i = 0; i < row; i++) {
            float beta = A[i + col*lda_val];
            for (int j = 0; j < col; j++) beta += A[i + j*lda_val] * A[row + j*lda_val];
            beta *= tau[k];
            A[i + col*lda_val] -= beta;
            for (int j = 0; j < col; j++) A[i + j*lda_val] -= beta * A[row + j*lda_val];
        }
    }
    (void)work;
}

FBR_EXPORT void sgerq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info) {
    sgerq2_(m, n, A, lda, tau, work, info);
}
