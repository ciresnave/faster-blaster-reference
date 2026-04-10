#include <blas_reference.h>

extern void dtgsy2_(char*, int*, int*, int*, const double*, int*, const double*, int*, double*, int*, const double*, int*, const double*, int*, double*, int*, double*, double*, double*, int*, int*, int*);

/* TGSYL - Solve generalized Sylvester equation A*R-L*B=scale*C, D*R-L*E=scale*F (driver). */
LAPACK_KERNEL FBR_EXPORT void dtgsyl_(char *trans, int *ijob, int *m, int *n,
    const double *a, int *lda, const double *b, int *ldb, double *c, int *ldc,
    const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
    double *scale, double *dif, double *work, int *lwork, int *iwork, int *info) {
    double rdsum;
    double rdscal;
    int m_;
    int n_;
    int pq;

    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0;
    if (dif)   *dif   = 0.0;
    m_ = *m;
    n_ = *n;
    if (m_ < 0) {
        *info = -3;
        return;
    }
    if (n_ < 0) {
        *info = -4;
        return;
    }
    if (!lda || *lda < (m_ > 1 ? m_ : 1)) {
        *info = -6;
        return;
    }
    if (!ldb || *ldb < (n_ > 1 ? n_ : 1)) {
        *info = -8;
        return;
    }
    if (!ldc || *ldc < (m_ > 1 ? m_ : 1)) {
        *info = -10;
        return;
    }
    if (!ldd || *ldd < (m_ > 1 ? m_ : 1)) {
        *info = -12;
        return;
    }
    if (!lde || *lde < (n_ > 1 ? n_ : 1)) {
        *info = -14;
        return;
    }
    if (!ldf || *ldf < (m_ > 1 ? m_ : 1)) {
        *info = -16;
        return;
    }
    if (m_<=0 || n_<=0) return;
    rdsum = 0.0;
    rdscal = 1.0;
    pq = m_ * n_;
    (void)work; (void)lwork; (void)iwork;
    /* Delegate to tgsy2_ which handles 1x1 block case */
    dtgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, &rdsum, &rdscal, iwork, &pq, info);
}