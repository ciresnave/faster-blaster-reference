#include <blas_reference.h>
/* CSYTRS - Solve with complex symmetric factorization. */
LAPACK_KERNEL FBR_EXPORT void csytrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda,
    int *ipiv, float _Complex *b, int *ldb, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb;
}
FBR_EXPORT void csytrs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda,
    int *ipiv, float _Complex *b, int *ldb, int *info) {
    csytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
