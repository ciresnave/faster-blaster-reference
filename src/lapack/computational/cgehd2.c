#include <blas_reference.h>
#include <math.h>

/* CGEHD2 - Reduce to upper Hessenberg form (unblocked, complex single). */
LAPACK_KERNEL FBR_EXPORT void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    int n_val = *n, ilo_val = *ilo - 1, ihi_val = *ihi - 1;
    int lda_val = *lda;
    *info = 0;
    if (n_val <= 0 || ilo_val >= ihi_val) return;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        float norm2 = 0.0f;
        for (int i = k + 2; i <= ihi_val; i++) {
            norm2 += crealf(A[i + k*lda_val])*crealf(A[i + k*lda_val])
                   + cimagf(A[i + k*lda_val])*cimagf(A[i + k*lda_val]);
        }
        float _Complex alpha = A[k+1 + k*lda_val];
        float alpha_abs = cabsf(alpha);

        if (norm2 == 0.0f && cimagf(alpha) == 0.0f && crealf(alpha) >= 0.0f) {
            tau[k - ilo_val] = 0.0f;
            continue;
        }
        float norm = sqrtf(alpha_abs*alpha_abs + norm2);
        float _Complex sign_a = (alpha_abs > 0.0f) ? (alpha / alpha_abs) : 1.0f;
        float _Complex beta = -sign_a * norm;
        tau[k - ilo_val] = conjf(beta - alpha) / conjf(beta);
        float _Complex inv = 1.0f / (alpha - beta);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = beta;

        /* Apply from left to A[k+1:ihi, k+1:n] */
        for (int j = k + 1; j < n_val; j++) {
            float _Complex dot = A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++)
                dot += conjf(A[i + k*lda_val]) * A[i + j*lda_val];
            float _Complex t = tau[k - ilo_val] * dot;
            A[k+1 + j*lda_val] -= t;
            for (int i = k + 2; i <= ihi_val; i++)
                A[i + j*lda_val] -= A[i + k*lda_val] * t;
        }
        /* Apply from right to A[0:ihi+1, k+1:ihi] */
        for (int i = 0; i <= ihi_val; i++) {
            float _Complex dot = A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++)
                dot += A[i + j*lda_val] * conjf(A[k + j*lda_val]);
            /* Note: right application uses conj(tau) for Hermitian reflector */
            /* Actually for Hessenberg, right application: H = I - tau*v*v^H, apply H to cols */
            /* For left apply: A' = (I - tau v v^H) A, dot = v^H * A_col */
            /* For right apply to rows: A' = A (I - tau v v^H) = A - (A v) * (tau v^H) */
            /* dot = A_row * v = sum_j A[i,j] * v[j-k-1] */
            float _Complex t = conjf(tau[k - ilo_val]) * dot;
            A[i + (k+1)*lda_val] -= t;
            for (int j = k + 2; j <= ihi_val; j++)
                A[i + j*lda_val] -= t * conjf(A[k + j*lda_val]);
        }
    }
    (void)work;
}

FBR_EXPORT void cgehd2(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info) {
    cgehd2_(n, ilo, ihi, A, lda, tau, work, info);
}
