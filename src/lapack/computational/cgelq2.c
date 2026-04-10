#include <blas_reference.h>
#include <math.h>

/* CGELQ2 - Unblocked LQ factorization (complex single precision). */
LAPACK_KERNEL FBR_EXPORT void cgelq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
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
        /* Compute norm of row k from column k+1 onward */
        float norm2 = 0.0f;
        for (int j = k + 1; j < n_val; j++) {
            float re = crealf(A[k + j*lda_val]);
            float im = cimagf(A[k + j*lda_val]);
            norm2 += re*re + im*im;
        }
        float alpha_re = crealf(A[k + k*lda_val]);
        float alpha_im = cimagf(A[k + k*lda_val]);
        float alpha_abs = sqrtf(alpha_re*alpha_re + alpha_im*alpha_im);

        if (norm2 == 0.0f && alpha_im == 0.0f && alpha_re >= 0.0f) {
            tau[k] = 0.0f;
            continue;
        }

        /* Compute beta = -sign(alpha) * ||row|| */
        float norm = sqrtf(alpha_re*alpha_re + alpha_im*alpha_im + norm2);
        float _Complex alpha = A[k + k*lda_val];
        float _Complex sign_alpha = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_alpha * norm;

        tau[k] = conjf(beta - alpha) / beta;  /* = (beta - alpha)* / beta taken as real computation */
        /* Re-derive: tau = (beta - conj(alpha)) / beta would be Hermitian case.
           For LQ: we use real tau (imaginary part 0 for the row reflector) */
        /* Standard: tau = (beta - alpha)/beta, but for complex LQ from left,
           apply H = I - tau * v * v^H where v has 1 in pos k, rest is row */
        float _Complex inv = 1.0f / (alpha - beta);
        for (int j = k + 1; j < n_val; j++)
            A[k + j*lda_val] *= inv;
        A[k + k*lda_val] = beta;
        tau[k] = conjf(beta - alpha) / conjf(beta);

        /* Apply H = I - tau * v * v^H to rows k+1..m (from right on submatrix) */
        for (int i = k + 1; i < m_val; i++) {
            float _Complex dot = A[i + k*lda_val];  /* entry in col k */
            for (int j = k + 1; j < n_val; j++)
                dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
            float _Complex t = tau[k] * dot;
            A[i + k*lda_val] -= t;
            for (int j = k + 1; j < n_val; j++)
                A[i + j*lda_val] -= t * A[k + j*lda_val];
        }
    }
    (void)work;
}
