#include <blas_reference.h>
#include <math.h>

/* ZGEHD2 - Reduce to upper Hessenberg form (unblocked, complex double). */
LAPACK_KERNEL FBR_EXPORT void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info) {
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
        double norm2 = 0.0;
        for (int i = k + 2; i <= ihi_val; i++) {
            norm2 += creal(A[i + k*lda_val])*creal(A[i + k*lda_val])
                   + cimag(A[i + k*lda_val])*cimag(A[i + k*lda_val]);
        }
        double _Complex alpha = A[k+1 + k*lda_val];
        double alpha_abs = cabs(alpha);

        if (norm2 == 0.0 && cimag(alpha) == 0.0 && creal(alpha) >= 0.0) {
            tau[k - ilo_val] = 0.0;
            continue;
        }
        double norm = sqrt(alpha_abs*alpha_abs + norm2);
        double _Complex sign_a = (alpha_abs > 0.0) ? (alpha / alpha_abs) : 1.0;
        double _Complex beta = -sign_a * norm;
        tau[k - ilo_val] = conj(beta - alpha) / conj(beta);
        double _Complex inv = 1.0 / (alpha - beta);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = beta;

        for (int j = k + 1; j < n_val; j++) {
            double _Complex dot = A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++)
                dot += conj(A[i + k*lda_val]) * A[i + j*lda_val];
            double _Complex t = tau[k - ilo_val] * dot;
            A[k+1 + j*lda_val] -= t;
            for (int i = k + 2; i <= ihi_val; i++)
                A[i + j*lda_val] -= A[i + k*lda_val] * t;
        }
        for (int i = 0; i <= ihi_val; i++) {
            double _Complex dot = A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++)
                dot += A[i + j * lda_val] * A[j + k * lda_val];
            double _Complex t = conj(tau[k - ilo_val]) * dot;
            A[i + (k+1)*lda_val] -= t;
            for (int j = k + 2; j <= ihi_val; j++)
                A[i + j * lda_val] -= t * conj(A[j + k * lda_val]);
        }
    }
    (void)work;
}
