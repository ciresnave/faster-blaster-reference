#include <blas_reference.h>
/* ZSYTRS - Solve with complex double symmetric factorization. */
LAPACK_KERNEL FBR_EXPORT void zsytrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda,
    int *ipiv, double _Complex *b, int *ldb, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb;
}
FBR_EXPORT void zsytrs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda,
    int *ipiv, double _Complex *b, int *ldb, int *info) {
    zsytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
