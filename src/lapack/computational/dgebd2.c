#include <stdint.h>

#include <blas_reference.h>
#include <math.h>

/* DGEBD2 - Reduce general matrix to bidiagonal form (unblocked, double precision). */
LAPACK_KERNEL FBR_EXPORT void dgebd2_(int *m, int *n, double *A, int *lda,
    double *d, double *e, double *tauq, double *taup, double *work, int *info) {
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
        double norm2 = 0.0;
        for (int i = k + 1; i < m_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        double alpha = A[k + k*lda_val];
        if (norm2 == 0.0 && alpha >= 0.0) {
            tauq[k] = 0.0; d[k] = alpha;
        } else {
            double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
            tauq[k] = (sigma - alpha) / sigma;
            double inv = 1.0 / (alpha - sigma);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0;
            d[k] = sigma;
            for (int j = k + 1; j < n_val; j++) {
                double dot = 0.0;
                for (int i = k; i < m_val; i++) dot += A[i + k*lda_val]*A[i + j*lda_val];
                dot *= tauq[k];
                for (int i = k; i < m_val; i++) A[i + j*lda_val] -= dot*A[i + k*lda_val];
            }
            A[k + k*lda_val] = sigma;
        }
        if (k < n_val - 1) {
            norm2 = 0.0;
            for (int j = k + 2; j < n_val; j++) norm2 += A[k + j*lda_val]*A[k + j*lda_val];
            alpha = A[k + (k+1)*lda_val];
            if (norm2 == 0.0 && alpha >= 0.0) {
                taup[k] = 0.0; e[k] = alpha;
            } else {
                double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
                taup[k] = (sigma - alpha) / sigma;
                double inv = 1.0 / (alpha - sigma);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0;
                e[k] = sigma;
                for (int i = k + 1; i < m_val; i++) {
                    double dot = 0.0;
                    for (int j = k + 1; j < n_val; j++) dot += A[k + j*lda_val]*A[i + j*lda_val];
                    dot *= taup[k];
                    for (int j = k + 1; j < n_val; j++) A[i + j*lda_val] -= dot*A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = sigma;
            }
        } else {
            if (k < n_val) taup[k] = 0.0;
        }
    }
    (void)work;
}
