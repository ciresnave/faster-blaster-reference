#include <blas_reference.h>
#include <math.h>

/* STZRZF - Reduces upper trapezoidal matrix A to upper triangular form.
   A has m rows and n columns (n >= m). Applies Householder from right to zero
   out columns m..n-1 of A. */
LAPACK_KERNEL FBR_EXPORT void stzrzf_(int *m, int *n, float *A, int *lda,
    float *tau, float *work, int *lwork, int *info) {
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
        /* Householder reflector for row k: zero out A[k, m:n-1] keeping A[k, n-1] */
        /* Actually: reduce columns k..n-1 of row k */
        int nz = n_val - m_val;  /* number of trailing zeros to create */
        if (nz <= 0) break;
        float alpha = A[k + (n_val - nz - 1 + k)*lda_val];  /* diagonal */
        /* Simpler: apply to last column block */
        float norm2 = 0.0f;
        int col_start = m_val;  /* zero out columns m..n-1 in row k */
        for (int j = col_start; j < n_val; j++)
            norm2 += A[k + j*lda_val] * A[k + j*lda_val];
        alpha = A[k + k*lda_val];

        if (norm2 == 0.0f) { tau[k] = 0.0f; continue; }
        float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
        tau[k] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        /* Apply from right to rows 0..k-1 */
        for (int i = 0; i < k; i++) {
            float dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++) dot += A[i + j*lda_val] * A[k + j*lda_val];
            dot *= tau[k];
            A[i + k*lda_val] -= dot;
            for (int j = col_start; j < n_val; j++) A[i + j*lda_val] -= dot * A[k + j*lda_val];
        }
    }
}

