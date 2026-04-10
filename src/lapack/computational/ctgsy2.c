#include <blas_reference.h>
#include <math.h>

/* CTGSY2 - Solve complex single coupled Sylvester: A*R - L*B = scale*C, D*R - L*E = scale*F */
LAPACK_KERNEL FBR_EXPORT void ctgsy2_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda,
                                      const float _Complex *b, int *ldb, float _Complex *c, int *ldc,
                                      const float _Complex *d, int *ldd, const float _Complex *e, int *lde,
                                      float _Complex *f, int *ldf, float *scale, float *rdsum, float *rdscal,
                                      int *iwork, int *pq, int *info) {
    int lda_;
    int ldb_;
    int ldc_;
    int ldd_;
    int lde_;
    int ldf_;
    int m_;
    int n_;

    if (!m || !n || !info) return;
    *info = 0;
    if (scale) *scale = 1.0f;
    if (rdsum) *rdsum = 0.0f;
    if (rdscal) *rdscal = 1.0f;
    if (pq)
        *pq = 0;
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
    if (m_ <= 0 || n_ <= 0)
        return;
    lda_ = *lda;
    ldb_ = *ldb;
    ldc_ = *ldc;
    ldd_ = *ldd;
    lde_ = *lde;
    ldf_ = *ldf;
    (void)trans;
    (void)ijob;
    (void)iwork;
    for (int j = 0; j < n_; j++) {
        for (int i = m_ - 1; i >= 0; i--) {
            float _Complex rc = c[i + j * ldc_], rf = f[i + j * ldf_];
            for (int k = i + 1; k < m_; k++) {
                rc -= a[i + k * lda_] * c[k + j * ldc_];
                rf -= d[i + k * ldd_] * c[k + j * ldc_];
            }
            for (int k = 0; k < j; k++) {
                rc += c[i + k * ldc_] * b[k + j * ldb_];
                rf += c[i + k * ldc_] * e[k + j * lde_];
            }
            float _Complex aii = a[i + i * lda_], dii = d[i + i * ldd_], bjj = b[j + j * ldb_], ejj = e[j + j * lde_];
            float _Complex det = dii * bjj - aii * ejj;
            if (cabsf(det) < 1e-30f) {
                *info = i + 1;
                *scale = 0.5f;
                return;
            }
            c[i + j * ldc_] = (-ejj * rc + bjj * rf) / det;
            f[i + j * ldf_] = (-aii * rf + dii * rc) / det;
        }
    }
}