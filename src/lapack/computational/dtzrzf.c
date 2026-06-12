#include <blas_reference.h>
#include <math.h>

/* DTZRZF - Reduces upper trapezoidal matrix to upper triangular (double). */
LAPACK_KERNEL FBR_EXPORT void dtzrzf_(int *m, int *n, double *A, int *lda,
    double *tau, double *work, int *lwork, int *info) {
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
        work[0] = (double)min_work;
    }
    if (*lwork == -1) {
        return;
    }
    if (m_val == 0) {
        return;
    }
    if (n_val == m_val) {
        for (int k = 0; k < m_val; ++k) {
            tau[k] = 0.0;
        }
        return;
    }

    for (int k = m_val - 1; k >= 0; k--) {
        int col_start = m_val;
        double norm2 = 0.0;
        for (int j = col_start; j < n_val; j++)
            norm2 += A[k + j*lda_val] * A[k + j*lda_val];
        double alpha = A[k + k*lda_val];

        if (norm2 == 0.0) { tau[k] = 0.0; continue; }
        double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
        tau[k] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = sigma;

        for (int i = 0; i < k; i++) {
            double dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++) dot += A[i + j*lda_val] * A[k + j*lda_val];
            dot *= tau[k];
            A[i + k*lda_val] -= dot;
            for (int j = col_start; j < n_val; j++) A[i + j*lda_val] -= dot * A[k + j*lda_val];
        }
    }
}

