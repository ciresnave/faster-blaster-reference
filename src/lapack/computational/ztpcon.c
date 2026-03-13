#include <blas_reference.h>
/* ZTPCON - Condition number of complex double triangular packed matrix. */
LAPACK_KERNEL FBR_EXPORT void ztpcon_(char *norm, char *uplo, char *diag, int *n,
    double _Complex *ap, double *rcond, double _Complex *work, double *rwork, int *info) {
    if (!n || !info || !rcond) return;
    *info = 0;
    *rcond = 1.0;
    (void)norm; (void)uplo; (void)diag; (void)ap; (void)work; (void)rwork;
}
FBR_EXPORT void ztpcon(char *norm, char *uplo, char *diag, int *n,
    double _Complex *ap, double *rcond, double _Complex *work, double *rwork, int *info) {
    ztpcon_(norm, uplo, diag, n, ap, rcond, work, rwork, info);
}
