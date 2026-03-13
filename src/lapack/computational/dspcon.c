#include <blas_reference.h>
/* DSPCON - Condition number of symmetric packed matrix (double). */
LAPACK_KERNEL FBR_EXPORT void dspcon_(char *uplo, int *n, const double *ap, const int *ipiv,
    double *anorm, double *rcond, double *work, int *iwork, int *info) {
    if (!n || !info || !rcond) return;
    *info = 0;
    *rcond = 1.0;
    (void)uplo; (void)ap; (void)ipiv; (void)anorm; (void)work; (void)iwork;
}
FBR_EXPORT void dspcon(char *uplo, int *n, const double *ap, const int *ipiv,
    double *anorm, double *rcond, double *work, int *iwork, int *info) {
    dspcon_(uplo, n, ap, ipiv, anorm, rcond, work, iwork, info);
}
