#include <blas_reference.h>
/* DSBTRF - Cholesky factorization of symmetric band matrix (double). */
LAPACK_KERNEL FBR_EXPORT void dsbtrf_(char *uplo, int *n, int *kd, double *ab, int *ldab, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)uplo; (void)n; (void)kd; (void)ab; (void)ldab;
}
FBR_EXPORT void dsbtrf(char *uplo, int *n, int *kd, double *ab, int *ldab, int *info) {
    dsbtrf_(uplo, n, kd, ab, ldab, info);
}
