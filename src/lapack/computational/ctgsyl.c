#include <blas_reference.h>

extern void ctgsy2_(char*, int*, int*, int*, const float _Complex*, int*, const float _Complex*, int*, float _Complex*, int*, const float _Complex*, int*, const float _Complex*, int*, float _Complex*, int*, float*, float*, float*, int*, int*, int*);

/* TGSYL - Solve generalized Sylvester equation A*R-L*B=scale*C, D*R-L*E=scale*F (driver). */
LAPACK_KERNEL FBR_EXPORT void ctgsyl_(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (dif)   *dif   = 0.0f;
    int m_=*m, n_=*n;
    if (m_<=0 || n_<=0) return;
    float rdsum=0.0f, rdscal=1.0f;
    int pq = m_ * n_;
    (void)work; (void)lwork; (void)iwork;
    /* Delegate to tgsy2_ which handles 1x1 block case */
    ctgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, &rdsum, &rdscal, iwork, &pq, info);
}
FBR_EXPORT void ctgsyl(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    ctgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}