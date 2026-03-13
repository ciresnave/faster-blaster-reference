#include <blas_reference.h>

/* STGSY2 - Solve 1x1/2x2 generalized Sylvester equation (real single, reference placeholder).
   HAS iwork, pq. */
LAPACK_KERNEL FBR_EXPORT void stgsy2_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *rdsum, float *rdscal,
    int *iwork, int *pq, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (rdsum) *rdsum = 0.0f;
    if (rdscal) *rdscal = 1.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)iwork; (void)pq;
}

FBR_EXPORT void stgsy2(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *rdsum, float *rdscal,
    int *iwork, int *pq, int *info) {
    stgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info);
}
