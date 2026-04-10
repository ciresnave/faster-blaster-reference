#include <stdint.h>

#include <blas_reference.h>
#include <math.h>

/* CGEBD2 - Reduce general matrix to bidiagonal form (unblocked, complex single). */
LAPACK_KERNEL FBR_EXPORT void cgebd2_(int *m, int *n, float _Complex *A, int *lda,
    float *d, float *e, float _Complex *tauq, float _Complex *taup,
    float _Complex *work, int *info) {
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
        /* Left Householder reflector (column k below diagonal) */
        float norm2 = 0.0f;
        for (int i = k + 1; i < m_val; i++) {
            float re = crealf(A[i + k*lda_val]);
            float im = cimagf(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[k + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tauq[k] = 0.0f;
            d[k] = crealf(alpha);
        } else {
            float norm = sqrtf(alpha_abs*alpha_abs + norm2);
            float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
            float _Complex beta = -sign_a * norm;
            tauq[k] = conjf(beta - alpha) / conjf(beta);
            float _Complex inv = 1.0f / (alpha - beta);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0f;
            d[k] = crealf(beta);  /* beta is real */
            /* Apply H_k = I - tauq[k] * v * v^H from left */
            for (int j = k + 1; j < n_val; j++) {
                float _Complex dot = conjf(A[k + k*lda_val]) * A[k + j*lda_val];
                for (int i = k + 1; i < m_val; i++)
                    dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
                dot = 0;  /* A[k,k]=1, recalculate */
                dot = A[k + j*lda_val];
                for (int i = k + 1; i < m_val; i++)
                    dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
                float _Complex t = tauq[k] * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
            A[k + k*lda_val] = beta;
        }

        if (k < n_val - 1) {
            /* Right Householder reflector (row k to the right of superdiagonal) */
            norm2 = 0.0f;
            for (int j = k + 2; j < n_val; j++) {
                float re = crealf(A[k + j*lda_val]);
                float im = cimagf(A[k + j*lda_val]);
                norm2 += re*re + im*im;
            }
            alpha = A[k + (k+1)*lda_val];
            alpha_abs = cabsf(alpha);

            if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
                taup[k] = 0.0f;
                e[k] = crealf(alpha);
            } else {
                float norm = sqrtf(alpha_abs*alpha_abs + norm2);
                float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
                float _Complex beta = -sign_a * norm;
                taup[k] = conjf(beta - alpha) / conjf(beta);
                float _Complex inv = 1.0f / (alpha - beta);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0f;
                e[k] = crealf(beta);
                /* Apply H_k from right to A[k+1:m, k+1:n] */
                for (int i = k + 1; i < m_val; i++) {
                    float _Complex dot = A[i + (k+1)*lda_val];
                    for (int j = k + 2; j < n_val; j++)
                        dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
                    float _Complex t = taup[k] * dot;
                    A[i + (k+1)*lda_val] -= t;
                    for (int j = k + 2; j < n_val; j++)
                        A[i + j*lda_val] -= t * A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = beta;
            }
        } else {
            if (k < n_val) taup[k] = 0.0f;
        }
    }
    (void)work;
}
