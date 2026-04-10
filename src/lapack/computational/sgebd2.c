#include <stdint.h>

#include <blas_reference.h>
#include <math.h>

/* SGEBD2 - Reduce general matrix to bidiagonal form (unblocked, single precision).
   Uses Householder reflectors from left and right alternately. */
LAPACK_KERNEL FBR_EXPORT void sgebd2_(int *m, int *n, float *A, int *lda,
    float *d, float *e, float *tauq, float *taup, float *work, int *info) {
    if (!m || !n || !lda || !info) return;
    int m_val = *m, n_val = *n, lda_val = *lda;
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
    if (m_val <= 0 || n_val <= 0) return;
    if (!A || !d || !e || !tauq || !taup)
        return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    for (int k = 0; k < minmn; k++) {
        /* Left reflector: eliminate below diagonal in column k */
        float norm2 = 0.0f;
        for (int i = k + 1; i < m_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        float alpha = A[k + k*lda_val];
        if (norm2 == 0.0f && alpha >= 0.0f) {
            tauq[k] = 0.0f;
            d[k] = alpha;
        } else {
            float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
            tauq[k] = (sigma - alpha) / sigma;
            float inv = 1.0f / (alpha - sigma);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0f;
            d[k] = sigma;
            /* Apply H_k from left to A[k:m, k+1:n] */
            for (int j = k + 1; j < n_val; j++) {
                float dot = 0.0f;
                for (int i = k; i < m_val; i++) dot += A[i + k*lda_val]*A[i + j*lda_val];
                dot *= tauq[k];
                for (int i = k; i < m_val; i++) A[i + j*lda_val] -= dot*A[i + k*lda_val];
            }
            A[k + k*lda_val] = sigma;
        }

        if (k < n_val - 1) {
            /* Right reflector: eliminate right of superdiagonal in row k */
            norm2 = 0.0f;
            for (int j = k + 2; j < n_val; j++) norm2 += A[k + j*lda_val]*A[k + j*lda_val];
            alpha = A[k + (k+1)*lda_val];
            if (norm2 == 0.0f && alpha >= 0.0f) {
                taup[k] = 0.0f;
                e[k] = alpha;
            } else {
                float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
                taup[k] = (sigma - alpha) / sigma;
                float inv = 1.0f / (alpha - sigma);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0f;
                e[k] = sigma;
                /* Apply H_k from right to A[k+1:m, k+1:n] */
                for (int i = k + 1; i < m_val; i++) {
                    float dot = 0.0f;
                    for (int j = k + 1; j < n_val; j++) dot += A[k + j*lda_val]*A[i + j*lda_val];
                    dot *= taup[k];
                    for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= dot*A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = sigma;
            }
        } else {
            if (k < n_val) taup[k] = 0.0f;
        }
    }
    (void)work;
}
