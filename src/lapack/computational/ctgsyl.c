#include <blas_reference.h>

/* CTGSYL - Solve complex generalized Sylvester equation (reference placeholder).
   Signature: const on a,b,d,e; no rwork. */
LAPACK_KERNEL FBR_EXPORT void ctgsyl_(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (dif) *dif = 0.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ctgsyl(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    ctgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
