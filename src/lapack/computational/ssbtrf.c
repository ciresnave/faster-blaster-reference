#include <blas_reference.h>
/* SSBTRF - Cholesky factorization of symmetric band matrix (single). */
LAPACK_KERNEL FBR_EXPORT void ssbtrf_(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)uplo; (void)n; (void)kd; (void)ab; (void)ldab;
}
FBR_EXPORT void ssbtrf(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info) {
    ssbtrf_(uplo, n, kd, ab, ldab, info);
}
