#include <blas_reference.h>

/* CTGSY2 - Solve 1x1 generalized Sylvester equation (complex single, reference placeholder).
   NO iwork/pq. */
LAPACK_KERNEL FBR_EXPORT void ctgsy2_(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *rdsum, float *rdscal, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (rdsum) *rdsum = 0.0f;
    if (rdscal) *rdscal = 1.0f;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
}

FBR_EXPORT void ctgsy2(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *rdsum, float *rdscal, int *info) {
    ctgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, info);
}
