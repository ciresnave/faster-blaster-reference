#include <blas_reference.h>

extern void ztgsy2_(char*, int*, int*, int*, const double _Complex*, int*, const double _Complex*, int*, double _Complex*, int*, const double _Complex*, int*, const double _Complex*, int*, double _Complex*, int*, double*, double*, double*, int*, int*, int*);

/* TGSYL - Solve generalized Sylvester equation A*R-L*B=scale*C, D*R-L*E=scale*F (driver). */
LAPACK_KERNEL FBR_EXPORT void ztgsyl_(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *dif, double _Complex *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (dif)   *dif   = 0.0;
    int m_=*m, n_=*n;
    if (m_<=0 || n_<=0) return;
    double rdsum=0.0, rdscal=1.0;
    int pq = m_ * n_;
    (void)work; (void)lwork; (void)iwork;
    /* Delegate to tgsy2_ which handles 1x1 block case */
    ztgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, &rdsum, &rdscal, iwork, &pq, info);
}
FBR_EXPORT void ztgsyl(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *dif, double _Complex *work, int *lwork, int *iwork, int *info) {
    ztgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}