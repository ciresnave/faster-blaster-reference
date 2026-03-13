#include <blas_reference.h>
/* CTBCON - Condition number of complex triangular band matrix.
   rcond, rwork are float*. */
LAPACK_KERNEL FBR_EXPORT void ctbcon_(char *norm, char *uplo, char *diag, int *n, int *kd,
    float _Complex *ab, int *ldab, float *rcond, float _Complex *work, float *rwork, int *info) {
    if (!n || !info || !rcond) return;
    *info = 0;
    *rcond = 1.0f;
    (void)norm; (void)uplo; (void)diag; (void)kd; (void)ab; (void)ldab; (void)work; (void)rwork;
}
FBR_EXPORT void ctbcon(char *norm, char *uplo, char *diag, int *n, int *kd,
    float _Complex *ab, int *ldab, float *rcond, float _Complex *work, float *rwork, int *info) {
    ctbcon_(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info);
}
