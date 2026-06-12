#include <blas_reference.h>

/* DGEQL2 - Unblocked QL factorization (double precision). */
LAPACK_KERNEL FBR_EXPORT void dgeql2_(int *m, int *n, double *A, int *lda, double *tau,
    double *work, int *info) {
    if (!m || !n || !lda || !info) {
        return;
    }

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
        int row = m_val - minmn + k;
        int col = n_val - minmn + k;
        double alpha = A[row + col*lda_val];
        double norm = 0.0;
        for (int i = 0; i < row; i++) norm += A[i + col*lda_val] * A[i + col*lda_val];
        norm = sqrt(norm);

        if (norm == 0.0 && alpha >= 0.0) { tau[k] = 0.0; continue; }

        double sigma = (alpha < 0.0) ? sqrt(alpha*alpha + norm*norm)
                                     : -sqrt(alpha*alpha + norm*norm);
        tau[k] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int i = 0; i < row; i++) A[i + col*lda_val] *= inv;
        A[row + col*lda_val] = sigma;

        for (int j = 0; j < col; j++) {
            double beta = A[row + j*lda_val];
            for (int i = 0; i < row; i++) beta += A[i + col*lda_val] * A[i + j*lda_val];
            beta *= tau[k];
            A[row + j*lda_val] -= beta;
            for (int i = 0; i < row; i++) A[i + j*lda_val] -= beta * A[i + col*lda_val];
        }
    }
    (void)work;
}

