#include <blas_reference.h>

/* STGEXC - Reorder real Schur factorization (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgexc_(int *wantq, int *wantz, int *n,
    float *a, int *lda, float *b, int *ldb,
    float *q, int *ldq, float *z, int *ldz,
    int *ifst, int *ilst, float *work, int *lwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst; (void)work; (void)lwork;
}

FBR_EXPORT void stgexc(int *wantq, int *wantz, int *n,
    float *a, int *lda, float *b, int *ldb,
    float *q, int *ldq, float *z, int *ldz,
    int *ifst, int *ilst, float *work, int *lwork, int *info) {
    stgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}
