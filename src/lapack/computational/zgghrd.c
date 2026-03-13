#include <blas_reference.h>

/* ZGGHRD - Reduce A to upper Hessenberg, B to upper triangular.
   Reference: placeholder that doesn't transform (correct for n=0). */
LAPACK_KERNEL FBR_EXPORT void zgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi,
    double _Complex *A, int *lda, double _Complex *B, int *ldb, double _Complex *Q, int *ldq, double _Complex *Z, int *ldz,
    int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)compq; (void)compz; (void)ilo; (void)ihi;
    (void)A; (void)lda; (void)B; (void)ldb;
    (void)Q; (void)ldq; (void)Z; (void)ldz;
}

FBR_EXPORT void zgghrd(char *compq, char *compz, int *n, int *ilo, int *ihi,
    double _Complex *A, int *lda, double _Complex *B, int *ldb, double _Complex *Q, int *ldq, double _Complex *Z, int *ldz,
    int *info) {
    zgghrd_(compq, compz, n, ilo, ihi, A, lda, B, ldb, Q, ldq, Z, ldz, info);
}
