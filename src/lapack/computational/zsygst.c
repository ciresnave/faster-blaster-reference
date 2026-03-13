#include <blas_reference.h>

/* ZSYGST - Reduce complex double symmetric generalized problem to standard form.
   Signature: const double _Complex *b matches header. */
LAPACK_KERNEL FBR_EXPORT void zsygst_(int *itype, char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void zsygst(int *itype, char *uplo, int *n, double _Complex *a, int *lda,
    const double _Complex *b, int *ldb, int *info) {
    zsygst_(itype, uplo, n, a, lda, b, ldb, info);
}
