#include <blas_reference.h>

/* DTGSNA - Eigenvalue condition numbers for generalized real double Schur form (placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgsna_(char *job, char *howmny, int *select, int *n,
    const double *a, int *lda, const double *b, int *ldb,
    const double *vl, int *ldvl, const double *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void dtgsna(char *job, char *howmny, int *select, int *n,
    const double *a, int *lda, const double *b, int *ldb,
    const double *vl, int *ldvl, const double *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double *work, int *lwork, int *iwork, int *info) {
    dtgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
