#include <blas_reference.h>

/* ZTGSY2 - Solve 1x1 generalized Sylvester equation (complex double, reference placeholder).
   NO iwork/pq. */
LAPACK_KERNEL FBR_EXPORT void ztgsy2_(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *rdsum, double *rdscal, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (rdsum) *rdsum = 0.0;
    if (rdscal) *rdscal = 1.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
}

FBR_EXPORT void ztgsy2(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *rdsum, double *rdscal, int *info) {
    ztgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, info);
}
