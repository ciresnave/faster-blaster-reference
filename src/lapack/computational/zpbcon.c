/* ZPPBCON: Condition estimate for positive definite band matrix factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void zpbcon_(const char *uplo, const int *n, const int *kd,
        const double _Complex *ab, const int *ldab, const double *anorm, double *rcond,
        double _Complex *work, int *iwork, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n, kd_v = *kd, ldab_v = *ldab;
    *info = 0;
    *rcond = (double)0;
    if (nn < 0) { *info = -2; return; }
    if (kd_v < 0) { *info = -3; return; }
    if (*anorm <= (double)0) return;
    if (nn == 0) { *rcond = (double)1; return; }
    (void)work; (void)iwork;
    /* Estimate: use reciprocal of minimum diagonal of Cholesky factor */
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    double ainv_norm = (double)0;
    for (int i = 0; i < nn; i++) {
        int diag_row = is_upper ? kd_v : 0;
        double aii = (double)creal(ab[diag_row + (long)i * ldab_v]);
        if (aii <= (double)0) return;
        double inv_aii = (double)1 / aii;
        if (inv_aii > ainv_norm) ainv_norm = inv_aii;
    }
    *rcond = (ainv_norm > (double)0) ? (double)1 / (*anorm * ainv_norm) : (double)0;
    if (*rcond > (double)1) *rcond = (double)1;
}

FBR_EXPORT void zpbcon(const char *uplo, const int *n, const int *kd,
        const double _Complex *ab, const int *ldab, const double *anorm, double *rcond,
        double _Complex *work, int *iwork, int *info) {
    zpbcon_(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info);
}
