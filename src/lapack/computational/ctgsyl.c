#include <blas_reference.h>

extern void ctgsy2_(char*, int*, int*, int*, const float _Complex*, int*, const float _Complex*, int*, float _Complex*, int*, const float _Complex*, int*, const float _Complex*, int*, float _Complex*, int*, float*, float*, float*, int*, int*, int*);

/* TGSYL - Solve generalized Sylvester equation A*R-L*B=scale*C, D*R-L*E=scale*F (driver). */
LAPACK_KERNEL FBR_EXPORT void ctgsyl_(char *trans, int *ijob, int *m, int *n,
    const float _Complex *a, int *lda, const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
    const float _Complex *d, int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf,
    float *scale, float *dif, float _Complex *work, int *lwork, int *iwork, int *info) {
    float rdsum;
    float rdscal;
    int m_;
    int n_;
    int pq;

    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (dif)   *dif   = 0.0f;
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
    rdsum = 0.0f;
    rdscal = 1.0f;
    pq = m_ * n_;
    (void)work; (void)lwork; (void)iwork;
    /* Delegate to tgsy2_ which handles 1x1 block case */
    ctgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, &rdsum, &rdscal, iwork, &pq, info);
}