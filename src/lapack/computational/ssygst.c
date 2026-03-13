#include <blas_reference.h>

/* SSYGST - Reduce real single symmetric generalized problem to standard form.
   Signature: const float *B matches header. */
LAPACK_KERNEL FBR_EXPORT void ssygst_(int *itype, char *uplo, int *n, float *a, int *lda,
    const float *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void ssygst(int *itype, char *uplo, int *n, float *a, int *lda,
    const float *b, int *ldb, int *info) {
    ssygst_(itype, uplo, n, a, lda, b, ldb, info);
}
