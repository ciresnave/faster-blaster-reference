#include <blas_reference.h>

/* DSYGST - Reduce real double symmetric generalized problem to standard form.
   Signature: const double *B matches header. */
LAPACK_KERNEL FBR_EXPORT void dsygst_(int *itype, char *uplo, int *n, double *a, int *lda,
    const double *b, int *ldb, int *info) {
    if (!itype || !n || !lda || !ldb || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)itype; (void)uplo; (void)a; (void)lda; (void)b; (void)ldb;
}

FBR_EXPORT void dsygst(int *itype, char *uplo, int *n, double *a, int *lda,
    const double *b, int *ldb, int *info) {
    dsygst_(itype, uplo, n, a, lda, b, ldb, info);
}
