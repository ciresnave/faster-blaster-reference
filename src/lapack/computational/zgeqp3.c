#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* ZGEQP3 - QR factorization with column pivoting (complex double precision). */
LAPACK_KERNEL FBR_EXPORT void zgeqp3_(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, int *lwork, double *rwork, int *info) {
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
    if (lda_val < (m_val > 1 ? m_val : 1)) {
        *info = -4;
        return;
    }
    if (*lwork == -1) {
        if (work) {
            work[0] = 1.0 + 0.0 * _Complex_I;
        }
        return;
    }
    if (*lwork < 1) {
        *info = -8;
        return;
    }
    if (m_val == 0 || n_val == 0)
        return;
    int minmn = (m_val < n_val) ? m_val : n_val;

    double *col_norms = (double*)malloc(n_val * sizeof(double));
    if (!col_norms) { *info = -1; return; }

    for (int j = 0; j < n_val; j++) {
        double nrm = 0.0;
        for (int i = 0; i < m_val; i++) {
            double re = creal(A[i + j*lda_val]);
            double im = cimag(A[i + j*lda_val]);
            nrm += re*re + im*im;
        }
        col_norms[j] = sqrt(nrm);
        if (jpvt[j] == 0) jpvt[j] = j + 1;
    }

    for (int k = 0; k < minmn; k++) {
        int pvt = k;
        for (int j = k + 1; j < n_val; j++)
            if (col_norms[j] > col_norms[pvt]) pvt = j;

        if (pvt != k) {
            for (int i = 0; i < m_val; i++) {
                double _Complex tmp = A[i + k*lda_val];
                A[i + k*lda_val] = A[i + pvt*lda_val];
                A[i + pvt*lda_val] = tmp;
            }
            double tmpn = col_norms[k]; col_norms[k] = col_norms[pvt]; col_norms[pvt] = tmpn;
            int tmpi = jpvt[k]; jpvt[k] = jpvt[pvt]; jpvt[pvt] = tmpi;
        }

        double norm2 = 0.0;
        for (int i = k + 1; i < m_val; i++) {
            double re = creal(A[i + k*lda_val]);
            double im = cimag(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        double _Complex alpha = A[k + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k] = 0.0;
        } else {
            double norm = sqrt(alpha_abs*alpha_abs + norm2);
            double _Complex sign_alpha = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
            double _Complex beta = -sign_alpha * norm;
            double _Complex inv = 1.0 / (alpha - beta);
            for (int i = k + 1; i < m_val; i++)
                A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = beta;
            tau[k] = conj(beta - alpha) / conj(beta);

            for (int j = k + 1; j < n_val; j++) {
                double _Complex dot = conj(A[k + j*lda_val]);
                for (int i = k + 1; i < m_val; i++)
                    dot += conj(A[i + k*lda_val]) * A[i + j*lda_val];
                double _Complex t = conj(tau[k]) * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
        }

        for (int j = k + 1; j < n_val; j++) {
            double nrm = 0.0;
            for (int i = k + 1; i < m_val; i++) {
                double re = creal(A[i + j*lda_val]);
                double im = cimag(A[i + j*lda_val]);
                nrm += re*re + im*im;
            }
            col_norms[j] = sqrt(nrm);
        }
    }

    free(col_norms);
    (void)work;
    (void)rwork;
}

/* zgeqp3: alias removed - faster-blaster generates zgeqp3 at load time */
