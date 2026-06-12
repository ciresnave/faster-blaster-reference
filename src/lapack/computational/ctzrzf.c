#include <blas_reference.h>
#include <math.h>

/* CTZRZF - Reduces upper trapezoidal matrix to upper triangular (complex single). */
LAPACK_KERNEL FBR_EXPORT void ctzrzf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !lwork || !info)
        return;

    int m_val = *m;
    int n_val = *n;
    int lda_val = *lda;
    int min_lda = (m_val > 1) ? m_val : 1;
    int min_work = (m_val > 1) ? m_val : 1;

    *info = 0;
    if (m_val < 0) {
        *info = -1;
        return;
    }
    if (n_val < m_val) {
        *info = -2;
        return;
    }
    if (lda_val < min_lda) {
        *info = -4;
        return;
    }
    if (*lwork != -1 && *lwork < min_work) {
        *info = -7;
        return;
    }

    if (work) {
        work[0] = (float)min_work;
    }
    if (*lwork == -1) {
        return;
    }
    if (m_val == 0) {
        return;
    }
    if (n_val == m_val) {
        for (int k = 0; k < m_val; ++k) {
            tau[k] = 0.0F;
        }
        return;
    }

    for (int k = m_val - 1; k >= 0; k--) {
        int col_start = m_val;
        float norm2 = 0.0f;
        for (int j = col_start; j < n_val; j++) {
            norm2 += crealf(A[k + j*lda_val])*crealf(A[k + j*lda_val])
                   + cimagf(A[k + j*lda_val])*cimagf(A[k + j*lda_val]);
        }
        float _Complex alpha = A[k + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f) { tau[k] = 0.0f; continue; }
        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_a * norm;
        tau[k] = conjf(beta - alpha) / conjf(beta);
        float _Complex inv = 1.0f / (alpha - beta);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;

        for (int i = 0; i < k; i++) {
            float _Complex dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++)
                dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
            float _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = col_start; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
}

