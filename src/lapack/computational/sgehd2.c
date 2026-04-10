#include <blas_reference.h>
#include <math.h>

/* SGEHD2 - Reduce to upper Hessenberg form (unblocked, single precision).
   Uses Householder reflectors applied from left and right. */
LAPACK_KERNEL FBR_EXPORT void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda,
    float *tau, float *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;

    int n_val = *n;
    int ilo_val = *ilo;
    int ihi_val = *ihi;
    int lda_val = *lda;

    *info = 0;
    if (n_val < 0) {
        *info = -1;
        return;
    }
    if (ilo_val < 1 || ilo_val > ((n_val > 0) ? n_val : 1)) {
        *info = -2;
        return;
    }
    if (ihi_val < ((ilo_val < n_val) ? ilo_val : n_val) || ihi_val > n_val) {
        *info = -3;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -5;
        return;
    }
    if (n_val <= 0 || ilo_val >= ihi_val) return;
    if (!A || !tau)
        return;

    ilo_val -= 1;
    ihi_val -= 1;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        /* Compute Householder reflector for column k, rows k+1..ihi */
        float norm2 = 0.0f;
        for (int i = k + 2; i <= ihi_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        float alpha = A[k+1 + k*lda_val];
        if (norm2 == 0.0f && alpha >= 0.0f) {
            tau[k - ilo_val] = 0.0f;
            continue;
        }
        float sigma = (alpha <= 0.0f) ? sqrtf(alpha*alpha + norm2) : -sqrtf(alpha*alpha + norm2);
        tau[k - ilo_val] = (sigma - alpha) / sigma;
        float inv = 1.0f / (alpha - sigma);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = sigma;

        /* Set v[0]=1 for reflector, apply from left to A[k+1:ihi, k+1:n] */
        float v0 = 1.0f;
        /* Apply H = I - tau * v * v^T from left */
        for (int j = k + 1; j < n_val; j++) {
            float dot = v0 * A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++) dot += A[i + k*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[k+1 + j*lda_val] -= v0 * dot;
            for (int i = k + 2; i <= ihi_val; i++) A[i + j*lda_val] -= A[i + k*lda_val] * dot;
        }

        /* Apply H from right to A[0:ihi+1, k+1:ihi] */
        for (int i = 0; i <= ihi_val; i++) {
            float dot = v0 * A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++)
                dot += A[j + k * lda_val] * A[i + j * lda_val];
            dot *= tau[k - ilo_val];
            A[i + (k+1)*lda_val] -= v0 * dot;
            for (int j = k + 2; j <= ihi_val; j++)
                A[i + j * lda_val] -= A[j + k * lda_val] * dot;
        }
    }
    (void)work;
}
