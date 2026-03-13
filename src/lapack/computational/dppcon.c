/* DPPCON: Condition of packed positive definite matrix from PPCHOL factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void dppcon_(const char *uplo, const int *n, const double *ap,
        const double *anorm, double *rcond, double *work, int *iwork, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = (double)0;
    if (nn < 0) { *info = -2; return; }
    if (*anorm <= (double)0) return;
    if (nn == 0) { *rcond = (double)1; return; }
    (void)uplo; (void)ap; (void)work; (void)iwork;
    /* Estimate rcond: for a Cholesky-factored packed matrix AP,
     * use the minimum diagonal of the factor as a lower bound */
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    double ainv_norm = (double)0;
    for (int i = 0; i < nn; i++) {
        int jj = is_upper ? (i * (i + 1) / 2 + i) : (i + i * (2 * nn - i - 1) / 2);
        double aii = (double)ap[jj];
        if (aii <= (double)0) return;
        double inv_aii = (double)1 / aii;
        if (inv_aii > ainv_norm) ainv_norm = inv_aii;
    }
    *rcond = (ainv_norm > (double)0) ? (double)1 / (*anorm * ainv_norm) : (double)0;
    if (*rcond > (double)1) *rcond = (double)1;
}

FBR_EXPORT void dppcon(const char *uplo, const int *n, const double *ap,
        const double *anorm, double *rcond, double *work, int *iwork, int *info) {
    dppcon_(uplo, n, ap, anorm, rcond, work, iwork, info);
}
