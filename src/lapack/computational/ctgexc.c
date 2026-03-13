#include <blas_reference.h>

/* CTGEXC - Reorder complex Schur factorization (reference placeholder).
   NOTE: Complex version has NO work/lwork parameters. */
LAPACK_KERNEL FBR_EXPORT void ctgexc_(int *wantq, int *wantz, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *q, int *ldq, float _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst;
}

FBR_EXPORT void ctgexc(int *wantq, int *wantz, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *q, int *ldq, float _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    ctgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}
