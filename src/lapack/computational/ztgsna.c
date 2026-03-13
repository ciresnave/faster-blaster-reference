#include <blas_reference.h>

/* ZTGSNA - Eigenvalue condition numbers for generalized complex double Schur form (placeholder). */
LAPACK_KERNEL FBR_EXPORT void ztgsna_(char *job, char *howmny, int *select, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
    const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double _Complex *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ztgsna(char *job, char *howmny, int *select, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
    const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr,
    double *s, double *dif, int *mm, int *m,
    double _Complex *work, int *lwork, int *iwork, int *info) {
    ztgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
