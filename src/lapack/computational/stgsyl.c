#include <blas_reference.h>

extern void stgsy2_(char*, int*, int*, int*, const float*, int*, const float*, int*, float*, int*, const float*, int*, const float*, int*, float*, int*, float*, float*, float*, int*, int*, int*);

/* TGSYL - Solve generalized Sylvester equation A*R-L*B=scale*C, D*R-L*E=scale*F (driver). */
LAPACK_KERNEL FBR_EXPORT void stgsyl_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *dif, float *work, int *lwork, int *iwork, int *info) {
    int m_;
    int n_;
    int pq;
    float rdsum;
    float rdscal;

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
    stgsy2_(trans, ijob, m, n, a, lda, b, ldb, c, ldc, d, ldd, e, lde, f, ldf, scale, &rdsum, &rdscal, iwork, &pq, info);
}