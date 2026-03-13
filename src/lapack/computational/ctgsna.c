#include <blas_reference.h>

/* CTGSNA - Eigenvalue condition numbers for generalized complex Schur form (placeholder).
   Signature: const on a, b, vl, vr; no rwork/lrwork. */
LAPACK_KERNEL FBR_EXPORT void ctgsna_(char *job, char *howmny, int *select, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
    const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float _Complex *work, int *lwork, int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    if (s && *n > 0) for (int i = 0; i < *n; i++) s[i] = 1.0f;
    if (dif && *n > 0) for (int i = 0; i < *n; i++) dif[i] = 1.0f;
    (void)job; (void)howmny; (void)select;
    (void)a; (void)lda; (void)b; (void)ldb;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ctgsna(char *job, char *howmny, int *select, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
    const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr,
    float *s, float *dif, int *mm, int *m,
    float _Complex *work, int *lwork, int *iwork, int *info) {
    ctgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
