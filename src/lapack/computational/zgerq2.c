#include <blas_reference.h>
#include <math.h>

/* ZGERQ2 - Unblocked RQ factorization (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgerq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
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
        int i_k = m_val - minmn + k;
        int j_k = n_val - minmn + k;
        double norm2 = 0.0;
        for (int j = 0; j < j_k; j++) {
            double re = creal(A[i_k + j*lda_val]);
            double im = cimag(A[i_k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[i_k + j_k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k] = 0.0;
            continue;
        }

        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_alpha * norm;

        double _Complex inv = 1.0 / (alpha - beta);
        for (int j = 0; j < j_k; j++)
            A[i_k + j*lda_val] *= inv;
        A[i_k + j_k*lda_val] = beta;
        tau[k] = conj(beta - alpha) / conj(beta);

        for (int i = 0; i < i_k; i++) {
            double _Complex dot = A[i + j_k*lda_val];
            for (int j = 0; j < j_k; j++)
                dot += A[i + j*lda_val] * conj(A[i_k + j*lda_val]);
            double _Complex t = tau[k] * dot;
            A[i + j_k*lda_val] -= t;
            for (int j = 0; j < j_k; j++)
                A[i + j*lda_val] -= t * conj(A[i_k + j*lda_val]);
        }
    }
    (void)work;
}
