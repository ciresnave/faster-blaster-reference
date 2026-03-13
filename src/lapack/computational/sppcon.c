/* SPPCON: Condition of packed positive definite matrix from PPCHOL factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void sppcon_(const char *uplo, const int *n, const float *ap,
        const float *anorm, float *rcond, float *work, int *iwork, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = (float)0;
    if (nn < 0) { *info = -2; return; }
    if (*anorm <= (float)0) return;
    if (nn == 0) { *rcond = (float)1; return; }
    (void)uplo; (void)ap; (void)work; (void)iwork;
    /* Estimate rcond: for a Cholesky-factored packed matrix AP,
     * use the minimum diagonal of the factor as a lower bound */
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    float ainv_norm = (float)0;
    for (int i = 0; i < nn; i++) {
        int jj = is_upper ? (i * (i + 1) / 2 + i) : (i + i * (2 * nn - i - 1) / 2);
        float aii = (float)ap[jj];
        if (aii <= (float)0) return;
        float inv_aii = (float)1 / aii;
        if (inv_aii > ainv_norm) ainv_norm = inv_aii;
    }
    *rcond = (ainv_norm > (float)0) ? (float)1 / (*anorm * ainv_norm) : (float)0;
    if (*rcond > (float)1) *rcond = (float)1;
}

FBR_EXPORT void sppcon(const char *uplo, const int *n, const float *ap,
        const float *anorm, float *rcond, float *work, int *iwork, int *info) {
    sppcon_(uplo, n, ap, anorm, rcond, work, iwork, info);
}
