#include <blas_reference.h>
#include <math.h>

/* ZTZRZF - Reduces upper trapezoidal matrix to upper triangular (complex double). */
LAPACK_KERNEL FBR_EXPORT void ztzrzf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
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
        for (int j = col_start; j < n_val; j++) {
            norm2 += creal(A[k + j*lda_val])*creal(A[k + j*lda_val])
                   + cimag(A[k + j*lda_val])*cimag(A[k + j*lda_val]);
        }
        double _Complex alpha = A[k + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0) { tau[k] = 0.0; continue; }
        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_a * norm;
        tau[k] = conj(beta - alpha) / conj(beta);
        double _Complex inv = 1.0 / (alpha - beta);
        for (int j = col_start; j < n_val; j++) A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;

        for (int i = 0; i < k; i++) {
            double _Complex dot = A[i + k*lda_val];
            for (int j = col_start; j < n_val; j++)
                dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
            double _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = col_start; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
}

