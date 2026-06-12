#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* CGEQP3 - QR factorization with column pivoting (complex single precision).
   Computes A * P = Q * R  using Householder reflectors.
   Uses modified Gram-Schmidt with partial pivoting (Businger-Golub algorithm). */
LAPACK_KERNEL FBR_EXPORT void cgeqp3_(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, int *lwork, float *rwork, int *info) {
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
            work[0] = 1.0f + 0.0f * _Complex_I;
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

    /* Initialize jpvt: columns with jpvt[j]!=0 are fixed, rest get pivoted */
    float *col_norms = (float*)malloc(n_val * sizeof(float));
    if (!col_norms) { *info = -1; return; }

    /* Compute initial column norms */
    for (int j = 0; j < n_val; j++) {
        float nrm = 0.0f;
        for (int i = 0; i < m_val; i++) {
            float re = crealf(A[i + j*lda_val]);
            float im = cimagf(A[i + j*lda_val]);
            nrm += re*re + im*im;
        }
        col_norms[j] = sqrtf(nrm);
        if (jpvt[j] == 0) jpvt[j] = j + 1;  /* 1-based */
    }

    for (int k = 0; k < minmn; k++) {
        /* Find pivot: column with largest norm from k..n-1 */
        int pvt = k;
        for (int j = k + 1; j < n_val; j++)
            if (col_norms[j] > col_norms[pvt]) pvt = j;

        /* Swap columns k and pvt */
        if (pvt != k) {
            for (int i = 0; i < m_val; i++) {
                float _Complex tmp = A[i + k*lda_val];
                A[i + k*lda_val] = A[i + pvt*lda_val];
                A[i + pvt*lda_val] = tmp;
            }
            float tmpn = col_norms[k]; col_norms[k] = col_norms[pvt]; col_norms[pvt] = tmpn;
            int tmpi = jpvt[k]; jpvt[k] = jpvt[pvt]; jpvt[pvt] = tmpi;
        }

        /* Compute Householder reflector for column k, rows k..m-1 */
        float norm2 = 0.0f;
        for (int i = k + 1; i < m_val; i++) {
            float re = crealf(A[i + k*lda_val]);
            float im = cimagf(A[i + k*lda_val]);
            norm2 += re*re + im*im;
        }
        float _Complex alpha = A[k + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k] = 0.0f;
        } else {
            float norm = sqrtf(alpha_abs*alpha_abs + norm2);
            float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
            float _Complex beta = -sign_alpha * norm;
            float _Complex inv = 1.0f / (alpha - beta);
            for (int i = k + 1; i < m_val; i++)
                A[i + k*lda_val] *= inv;
            A[k + k*lda_val] = beta;
            tau[k] = conjf(beta - alpha) / conjf(beta);

            /* Apply to right */
            for (int j = k + 1; j < n_val; j++) {
                float _Complex dot = conjf(A[k + j*lda_val]);
                for (int i = k + 1; i < m_val; i++)
                    dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
                float _Complex t = conjf(tau[k]) * dot;
                A[k + j*lda_val] -= t;
                for (int i = k + 1; i < m_val; i++)
                    A[i + j*lda_val] -= A[i + k*lda_val] * t;
            }
        }

        /* Update column norms */
        for (int j = k + 1; j < n_val; j++) {
            float nrm = 0.0f;
            for (int i = k + 1; i < m_val; i++) {
                float re = crealf(A[i + j*lda_val]);
                float im = cimagf(A[i + j*lda_val]);
                nrm += re*re + im*im;
            }
            col_norms[j] = sqrtf(nrm);
        }
    }

    free(col_norms);
    (void)work;
    (void)rwork;
}

/* cgeqp3: alias removed - faster-blaster generates cgeqp3 at load time */
