#include <blas_reference.h>

/* DTGEXC - Reorder real double Schur factorization (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgexc_(int *wantq, int *wantz, int *n,
    double *a, int *lda, double *b, int *ldb,
    double *q, int *ldq, double *z, int *ldz,
    int *ifst, int *ilst, double *work, int *lwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)wantq; (void)wantz;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)q; (void)ldq; (void)z; (void)ldz;
    (void)ifst; (void)ilst; (void)work; (void)lwork;
}

FBR_EXPORT void dtgexc(int *wantq, int *wantz, int *n,
    double *a, int *lda, double *b, int *ldb,
    double *q, int *ldq, double *z, int *ldz,
    int *ifst, int *ilst, double *work, int *lwork, int *info) {
    dtgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}
