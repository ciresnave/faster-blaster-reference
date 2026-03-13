#include <blas_reference.h>

/* STGSNA - Eigenvalue condition numbers for generalized real Schur form (placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgsna_(char *job, char *howmny, int *select, int *n,
    const float *a, int *lda, const float *b, int *ldb,
    const float *vl, int *ldvl, const float *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0f;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0f;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void stgsna(char *job, char *howmny, int *select, int *n,
    const float *a, int *lda, const float *b, int *ldb,
    const float *vl, int *ldvl, const float *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float *work, int *lwork, int *iwork, int *info) {
    stgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
