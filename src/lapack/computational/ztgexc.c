#include <blas_reference.h>

/* ZTGEXC - Reorder complex double Schur factorization (reference placeholder).
   NOTE: Complex version has NO work/lwork parameters. */
LAPACK_KERNEL FBR_EXPORT void ztgexc_(int *wantq, int *wantz, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *q, int *ldq, double _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst;
}

FBR_EXPORT void ztgexc(int *wantq, int *wantz, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *q, int *ldq, double _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    ztgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}
