#include <blas_reference.h>
#include <math.h>

/* DGEHD2 - Reduce to upper Hessenberg form (unblocked, double precision). */
LAPACK_KERNEL FBR_EXPORT void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda,
    double *tau, double *work, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    int n_val = *n, ilo_val = *ilo - 1, ihi_val = *ihi - 1;
    int lda_val = *lda;
    *info = 0;
    if (n_val <= 0 || ilo_val >= ihi_val) return;

    for (int k = ilo_val; k < ihi_val - 1; k++) {
        double norm2 = 0.0;
        for (int i = k + 2; i <= ihi_val; i++) norm2 += A[i + k*lda_val]*A[i + k*lda_val];
        double alpha = A[k+1 + k*lda_val];
        if (norm2 == 0.0 && alpha >= 0.0) {
            tau[k - ilo_val] = 0.0;
            continue;
        }
        double sigma = (alpha <= 0.0) ? sqrt(alpha*alpha + norm2) : -sqrt(alpha*alpha + norm2);
        tau[k - ilo_val] = (sigma - alpha) / sigma;
        double inv = 1.0 / (alpha - sigma);
        for (int i = k + 2; i <= ihi_val; i++) A[i + k*lda_val] *= inv;
        A[k+1 + k*lda_val] = sigma;

        for (int j = k + 1; j < n_val; j++) {
            double dot = A[k+1 + j*lda_val];
            for (int i = k + 2; i <= ihi_val; i++) dot += A[i + k*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[k+1 + j*lda_val] -= dot;
            for (int i = k + 2; i <= ihi_val; i++) A[i + j*lda_val] -= A[i + k*lda_val] * dot;
        }
        for (int i = 0; i <= ihi_val; i++) {
            double dot = A[i + (k+1)*lda_val];
            for (int j = k + 2; j <= ihi_val; j++) dot += A[k + j*lda_val] * A[i + j*lda_val];
            dot *= tau[k - ilo_val];
            A[i + (k+1)*lda_val] -= dot;
            for (int j = k + 2; j <= ihi_val; j++) A[i + j*lda_val] -= A[k + j*lda_val] * dot;
        }
    }
    (void)work;
}

FBR_EXPORT void dgehd2(int *n, int *ilo, int *ihi, double *A, int *lda,
    double *tau, double *work, int *info) {
    dgehd2_(n, ilo, ihi, A, lda, tau, work, info);
}
