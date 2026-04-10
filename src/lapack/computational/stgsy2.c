#include <blas_reference.h>
#include <math.h>

/* STGSY2 - Solve coupled real Sylvester equations (1x1 block version):
   A*R - L*B = scale*C,  D*R - L*E = scale*F
   A, D are m x m quasi-upper-triangular; B, E are n x n upper triangular.
   Reference implementation: assumes all 1x1 diagonal blocks (real eigenvalues). */
LAPACK_KERNEL FBR_EXPORT void stgsy2_(char *trans, int *ijob, int *m, int *n,
    const float *a, int *lda, const float *b, int *ldb, float *c, int *ldc,
    const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
    float *scale, float *rdsum, float *rdscal,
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
    if (pq) *pq = 0;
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
    lda_ = *lda;
    ldb_ = *ldb;
    ldc_ = *ldc;
    ldd_ = *ldd;
    lde_ = *lde;
    ldf_ = *ldf;
    (void)trans; (void)ijob; (void)iwork;
    /* Solve by back-substitution assuming all 1x1 blocks */
    for (int j=0; j<n_; j++) {
        for (int i=m_-1; i>=0; i--) {
            /* Compute RHS for (i,j) */
            float rc = c[i+j*ldc_];
            float rf = f[i+j*ldf_];
            for (int k=i+1; k<m_; k++) { rc -= a[i+k*lda_]*c[k+j*ldc_]; rf -= d[i+k*ldd_]*c[k+j*ldc_]; }
            for (int k=0; k<j; k++) { rc += c[i+k*ldc_]*b[k+j*ldb_]; rf += c[i+k*ldc_]*e[k+j*lde_]; }
            /* Solve 2x2: [[aii, -bjj],[dii,-ejj]] * [r; l] = [rc; rf] */
            float aii=a[i+i*lda_], dii=d[i+i*ldd_], bjj=b[j+j*ldb_], ejj=e[j+j*lde_];
            float det = dii*bjj - aii*ejj;
            if (fabsf(det) < 1e-30f) { *info = i+1; *scale = 0.5f; return; }
            c[i+j*ldc_] = (-ejj*rc + bjj*rf) / det;
            f[i+j*ldf_] = (-aii*rf + dii*rc) / det;
        }
    }
}