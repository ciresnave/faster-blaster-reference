#include <blas_reference.h>
#include <math.h>

/* ZGELQ2 - Unblocked LQ factorization (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgelq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
    if (!m || !n || !lda || !info) {
        return;
    }

    int m_val = *m;
    int n_val = *n;
    int lda_val = *lda;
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
    if (m_val == 0 || n_val == 0) {
        return;
    }

    int minmn = (m_val < n_val) ? m_val : n_val;
    if (!A || (minmn > 0 && !tau)) {
        return;
    }

    for (int k = 0; k < minmn; k++) {
        double norm2 = 0.0;
        for (int j = k + 1; j < n_val; j++) {
            double re = creal(A[k + j*lda_val]);
            double im = cimag(A[k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        double alpha_re = creal(A[k + k*lda_val]);
        double alpha_im = cimag(A[k + k*lda_val]);
        double alpha_abs = sqrt(alpha_re*alpha_re + alpha_im*alpha_im);

        if (norm2 == 0.0 && alpha_im == 0.0 && alpha_re >= 0.0) {
            tau[k] = 0.0;
            continue;
        }

        double norm = sqrt(alpha_re*alpha_re + alpha_im*alpha_im + norm2);
        double _Complex alpha = A[k + k*lda_val];
        double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_alpha * norm;

        double _Complex inv = 1.0 / (alpha - beta);
        for (int j = k + 1; j < n_val; j++)
            A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;
        tau[k] = conj(beta - alpha) / conj(beta);

        for (int i = k + 1; i < m_val; i++) {
            double _Complex dot = A[i + k*lda_val];
            for (int j = k + 1; j < n_val; j++)
                dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
            double _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = k + 1; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
    (void)work;
}
