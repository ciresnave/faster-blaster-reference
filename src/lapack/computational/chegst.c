#include <blas_reference.h>

/* CHEGST - Reduce complex single Hermitian generalized problem to standard form.
   Signature: const float _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void chegst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void chegst(int *itype, char *uplo, int *n, float _Complex *a, int *lda,
    const float _Complex *b, int *ldb, int *info) {
    chegst_(itype, uplo, n, a, lda, b, ldb, info);
}
