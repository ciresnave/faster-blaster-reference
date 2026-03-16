#include <blas_reference.h>

extern void stgsy2_(char*, int*, int*, int*, const float*, int*, const float*, int*, float*, int*, const float*, int*, const float*, int*, float*, int*, float*, float*, float*, int*, int*, int*);

/* TGSYL - Solve generalized Sylvester equation A*R-L*B=scale*C, D*R-L*E=scale*F (driver). */
LAPACK_KERNEL FBR_EXPORT void stgsyl_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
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
    stgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, &rdsum, &rdscal, iwork, &pq, info);
}
FBR_EXPORT void stgsyl(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
    stgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}