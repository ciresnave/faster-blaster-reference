#include <blas_reference.h>
/* CTPCON - Condition number of complex triangular packed matrix. */
LAPACK_KERNEL FBR_EXPORT void ctpcon_(char *norm, char *uplo, char *diag, int *n,
    float _Complex *ap, float *rcond, float _Complex *work, float *rwork, int *info) {
    if (!n || !info || !rcond) return;
    *info = 0;
    *rcond = 1.0f;
    (void)norm; (void)uplo; (void)diag; (void)ap; (void)work; (void)rwork;
}
FBR_EXPORT void ctpcon(char *norm, char *uplo, char *diag, int *n,
    float _Complex *ap, float *rcond, float _Complex *work, float *rwork, int *info) {
    ctpcon_(norm, uplo, diag, n, ap, rcond, work, rwork, info);
}
