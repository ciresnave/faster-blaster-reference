#include <blas_reference.h>

/* ZTGSYL - Solve complex double generalized Sylvester equation (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void ztgsyl_(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *dif, double _Complex *work, int *lwork, int *iwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (dif) *dif = 0.0;
    (void)trans; (void)ijob;
    (void)a; (void)lda; (void)b; (void)ldb; (void)c; (void)ldc;
    (void)d; (void)ldd; (void)e; (void)lde; (void)f; (void)ldf;
    (void)work; (void)lwork; (void)iwork;
}

FBR_EXPORT void ztgsyl(char *trans, int *ijob, int *m, int *n,
    const double _Complex *a, int *lda, const double _Complex *b, int *ldb, double _Complex *c, int *ldc,
    const double _Complex *d, int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf,
    double *scale, double *dif, double _Complex *work, int *lwork, int *iwork, int *info) {
    ztgsyl_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, dif, work, lwork, iwork, info);
}
