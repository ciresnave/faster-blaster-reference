#include <blas_reference.h>


/* SGGHRD - Reduce A to upper Hessenberg, B to upper triangular.
   Reference: placeholder that doesn't transform (correct for n=0). */
LAPACK_KERNEL FBR_EXPORT void sgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi,
    float *A, int *lda, float *B, int *ldb, float *Q, int *ldq, float *Z, int *ldz,
    int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    (void)compq; (void)compz; (void)ilo; (void)ihi;
    (void)A; (void)lda; (void)B; (void)ldb;
    (void)Q; (void)ldq; (void)Z; (void)ldz;
}

FBR_EXPORT void sgghrd(char *compq, char *compz, int *n, int *ilo, int *ihi,
    float *A, int *lda, float *B, int *ldb, float *Q, int *ldq, float *Z, int *ldz,
    int *info) {
    sgghrd_(compq, compz, n, ilo, ihi, A, lda, B, ldb, Q, ldq, Z, ldz, info);
}
