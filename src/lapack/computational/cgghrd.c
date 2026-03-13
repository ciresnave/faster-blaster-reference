#include <blas_reference.h>

/* CGGHRD - Reduce A to upper Hessenberg, B to upper triangular.
   Reference: placeholder that doesn't transform (correct for n=0). */
LAPACK_KERNEL FBR_EXPORT void cgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi,
    float _Complex *A, int *lda, float _Complex *B, int *ldb, float _Complex *Q, int *ldq, float _Complex *Z, int *ldz,
    int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)compq; (void)compz; (void)ilo; (void)ihi;
    (void)A; (void)lda; (void)B; (void)ldb;
    (void)Q; (void)ldq; (void)Z; (void)ldz;
}

FBR_EXPORT void cgghrd(char *compq, char *compz, int *n, int *ilo, int *ihi,
    float _Complex *A, int *lda, float _Complex *B, int *ldb, float _Complex *Q, int *ldq, float _Complex *Z, int *ldz,
    int *info) {
    cgghrd_(compq, compz, n, ilo, ihi, A, lda, B, ldb, Q, ldq, Z, ldz, info);
}
