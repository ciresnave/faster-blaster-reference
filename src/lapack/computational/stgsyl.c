#include <blas_reference.h>

/* STGSYL - Solve generalized Sylvester equation (real single blocked, reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgsyl_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (dif) *dif = 0.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void stgsyl(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
    stgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
