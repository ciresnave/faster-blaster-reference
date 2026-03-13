#include <blas_reference.h>

/* DTGSY2 - Solve 1x1/2x2 generalized Sylvester equation (real double, reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgsy2_(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *rdsum, double *rdscal,
    int *iwork, int *pq, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (rdsum) *rdsum = 0.0;
    if (rdscal) *rdscal = 1.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)iwork; (void)pq;
}

FBR_EXPORT void dtgsy2(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *rdsum, double *rdscal,
    int *iwork, int *pq, int *info) {
    dtgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, rdsum, rdscal, iwork, pq, info);
}
