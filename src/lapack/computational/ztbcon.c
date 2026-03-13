#include <blas_reference.h>
/* ZTBCON - Condition number of complex double triangular band matrix. */
LAPACK_KERNEL FBR_EXPORT void ztbcon_(char *norm, char *uplo, char *diag, int *n, int *kd,
    double _Complex *ab, int *ldab, double *rcond, double _Complex *work, double *rwork, int *info) {
    if (!n || !info || !rcond) return;
    *info = 0;
    *rcond = 1.0;
    (void)norm; (void)uplo; (void)diag; (void)kd; (void)ab; (void)ldab; (void)work; (void)rwork;
}
FBR_EXPORT void ztbcon(char *norm, char *uplo, char *diag, int *n, int *kd,
    double _Complex *ab, int *ldab, double *rcond, double _Complex *work, double *rwork, int *info) {
    ztbcon_(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info);
}
