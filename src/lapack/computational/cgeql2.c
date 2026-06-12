#include <blas_reference.h>
#include <math.h>

/* CGEQL2 - Unblocked QL factorization (complex single precision).
   Computes A = Q * L where Q is unitary and L is lower triangular.
   Householder reflectors are applied from the bottom-right. */
LAPACK_KERNEL FBR_EXPORT void cgeql2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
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
    int minmn = (m_val < n_val) ? m_val : n_val;
    if (!A || (minmn > 0 && !tau)) {
        return;
    }

    for (int k = minmn - 1; k >= 0; k--) {
        int i_k = m_val - minmn + k; /* row index */
        int j_k = n_val - minmn + k; /* col index */
        /* Compute Householder reflector for column j_k, rows 0..i_k */
        float norm2 = 0.0f;
        for (int i = 0; i < i_k; i++) {
            float re = crealf(A[i + j_k*lda_val]);
            float im = cimagf(A[i + j_k*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[i_k + j_k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k] = 0.0f;
            continue;
        }

        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_alpha * norm;

        float _Complex inv = 1.0f / (alpha - beta);
        for (int i = 0; i < i_k; i++)
            A[i + j_k*lda_val] *= inv;
        A[i_k + j_k*lda_val] = beta;
        tau[k] = conjf(beta - alpha) / conjf(beta);

        /* Apply H = I - tau * v * v^H to columns left of j_k */
        for (int j = 0; j < j_k; j++) {
            float _Complex dot = A[i_k + j*lda_val];
            for (int i = 0; i < i_k; i++)
                dot += conjf(A[i + j_k*lda_val]) * A[i + j*lda_val];
            float _Complex t = tau[k] * dot;
            A[i_k + j*lda_val] -= t;
            for (int i = 0; i < i_k; i++)
                A[i + j*lda_val] -= t * conjf(A[i + j_k*lda_val]);
        }
    }
    (void)work;
}

