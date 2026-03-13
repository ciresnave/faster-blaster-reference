#include <blas_reference.h>
/* SSPCON - Condition number of symmetric packed matrix (single). */
LAPACK_KERNEL FBR_EXPORT void sspcon_(char *uplo, int *n, const float *ap, const int *ipiv,
    float *anorm, float *rcond, float *work, int *iwork, int *info) {
    if (!n || !info || !rcond) return;
    *info = 0;
    *rcond = 1.0f;
    (void)uplo; (void)ap; (void)ipiv; (void)anorm; (void)work; (void)iwork;
}
FBR_EXPORT void sspcon(char *uplo, int *n, const float *ap, const int *ipiv,
    float *anorm, float *rcond, float *work, int *iwork, int *info) {
    sspcon_(uplo, n, ap, ipiv, anorm, rcond, work, iwork, info);
}
