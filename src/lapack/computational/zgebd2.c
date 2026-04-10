#include <stdint.h>

#include <blas_reference.h>
#include <math.h>

/* ZGEBD2 - Reduce general matrix to bidiagonal form (unblocked, complex double). */
LAPACK_KERNEL FBR_EXPORT void zgebd2_(int *m, int *n, double _Complex *A, int *lda,
    double *d, double *e, double _Complex *tauq, double _Complex *taup,
    double _Complex *work, int *info) {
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
        for (int i = k + 1; i < m_val; i++) {
            double re = creal(A[i + k*lda_val]);
            double im = cimag(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[k + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tauq[k] = 0.0;
            d[k] = creal(alpha);
        } else {
            double norm = sqrt(alpha_abs*alpha_abs + norm2);
            double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
            double _Complex beta = -sign_a * norm;
            tauq[k] = conj(beta - alpha) / conj(beta);
            double _Complex inv = 1.0 / (alpha - beta);
            for (int i = k + 1; i < m_val; i++) A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = 1.0;
            d[k] = creal(beta);
            for (int j = k + 1; j < n_val; j++) {
                double _Complex dot = A[k + j*lda_val];
                for (int i = k + 1; i < m_val; i++)
                    dot += conj(A[i + k*lda_val]) * A[i + j*lda_val];
                double _Complex t = tauq[k] * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
            A[k + k*lda_val] = beta;
        }

        if (k < n_val - 1) {
            norm2 = 0.0;
            for (int j = k + 2; j < n_val; j++) {
                double re = creal(A[k + j*lda_val]);
                double im = cimag(A[k + j*lda_val]);
                norm2 += re*re + im*im;
            }
            alpha = A[k + (k+1)*lda_val];
            alpha_abs = cabs(alpha);

            if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
                taup[k] = 0.0;
                e[k] = creal(alpha);
            } else {
                double norm = sqrt(alpha_abs*alpha_abs + norm2);
                double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
                double _Complex beta = -sign_a * norm;
                taup[k] = conj(beta - alpha) / conj(beta);
                double _Complex inv = 1.0 / (alpha - beta);
                for (int j = k + 2; j < n_val; j++) A[k + j*lda_val] *= inv;
                A[k + (k+1)*lda_val] = 1.0;
                e[k] = creal(beta);
                for (int i = k + 1; i < m_val; i++) {
                    double _Complex dot = A[i + (k+1)*lda_val];
                    for (int j = k + 2; j < n_val; j++)
                        dot += A[i + j*lda_val] * conj(A[k + j*lda_val]);
                    double _Complex t = taup[k] * dot;
                    A[i + (k+1)*lda_val] -= t;
                    for (int j = k + 2; j < n_val; j++)
                        A[i + j*lda_val] -= t * A[k + j*lda_val];
                }
                A[k + (k+1)*lda_val] = beta;
            }
        } else {
            if (k < n_val) taup[k] = 0.0;
        }
    }
    (void)work;
}
