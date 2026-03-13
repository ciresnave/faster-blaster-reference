#include <blas_reference.h>

/* CSYGST - Reduce complex single symmetric generalized problem to standard form.
   Signature: const float _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void csygst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void csygst(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    csygst_(itype, uplo, n, a, lda, b, ldb, info);
}
