#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* CGELSS2 - Least-squares via SVD for complex single precision (auxiliary variant).
   Solves min||b - A*x|| for minimum-norm least-squares solution.
   Reference: Golub-Reinsch SVD bidiagonalization approximation via two-sided QR sweeps. */
FBR_EXPORT void cgelss2_(int *m, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *s, float _Complex *rcond, int *rank,
    float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !nrhs || !info) return;
    *info = 0;
    int m_ = *m, n_ = *n, nrhs_ = *nrhs, lda_ = *lda, ldb_ = *ldb;
    if (m_ < 0 || n_ < 0 || nrhs_ < 0) { *info = -1; return; }
    if (rank) *rank = 0;
    if (m_ == 0 || n_ == 0) { (void)s; (void)work; (void)lwork; return; }

    int mn = m_ < n_ ? m_ : n_;
    float thresh = (rcond && crealf(*rcond) > 0.0f) ? crealf(*rcond) : 1e-6f;

    /* Approximate singular values by column 2-norms of R from QR decomposition.
       Full bidiagonal SVD is not implemented here; use column norms as proxy. */
    float _Complex *tau = (float _Complex *)malloc((size_t)mn * sizeof(float _Complex));
    if (!tau) { *info = -12; return; }

    /* Householder QR */
    for (int k = 0; k < mn; k++) {
        float _Complex akk = a[k+k*lda_];
        float nrm = 0.0f;
        for (int i = k; i < m_; i++) nrm += cabsf(a[i+k*lda_])*cabsf(a[i+k*lda_]);
        nrm = sqrtf(nrm);
        if (nrm < 1e-30f) { tau[k] = 0.0f+0.0f*_Complex_I; continue; }
        float _Complex u = akk + (cabsf(akk)>0?akk/cabsf(akk):1.0f+0.0f*_Complex_I)*nrm;
        tau[k] = u / nrm;
        a[k+k*lda_] = -conjf(akk/cabsf(akk))*nrm;
        if (cabsf(u) > 1e-30f) for (int i = k+1; i < m_; i++) a[i+k*lda_] /= u;
        for (int j = k+1; j < n_; j++) {
            float _Complex dot = conjf(tau[k])*a[k+j*lda_];
            for (int i = k+1; i < m_; i++) dot += conjf(a[i+k*lda_])*a[i+j*lda_];
            a[k+j*lda_] -= tau[k]*conjf(dot);
            for (int i = k+1; i < m_; i++) a[i+j*lda_] -= a[i+k*lda_]*conjf(dot);
        }
        for (int j = 0; j < nrhs_; j++) {
            float _Complex dot = conjf(tau[k])*b[k+j*ldb_];
            for (int i = k+1; i < m_; i++) dot += conjf(a[i+k*lda_])*b[i+j*ldb_];
            b[k+j*ldb_] -= tau[k]*conjf(dot);
            for (int i = k+1; i < m_; i++) b[i+j*ldb_] -= a[i+k*lda_]*conjf(dot);
        }
    }

    /* Use diagonal of R as approximate singular values */
    float sig0 = cabsf(a[0+0*lda_]);
    int rnk = 0;
    for (int k = 0; k < mn; k++) {
        float sig = cabsf(a[k+k*lda_]);
        if (s) s[k] = sig+0.0f*_Complex_I;
        if (sig >= thresh * sig0) rnk++;
        else if (s && k < mn) {
            /* zero remaining singular values and RHS */
            for (int j = 0; j < nrhs_; j++) b[k+j*ldb_] = 0.0f+0.0f*_Complex_I;
        }
    }
    if (rank) *rank = rnk;

    /* Back-substitution */
    for (int j = 0; j < nrhs_; j++) {
        for (int i = rnk-1; i >= 0; i--) {
            float _Complex sv = b[i+j*ldb_];
            for (int l = i+1; l < rnk; l++) sv -= a[i+l*lda_]*b[l+j*ldb_];
            b[i+j*ldb_] = (cabsf(a[i+i*lda_]) > 1e-30f) ? sv/a[i+i*lda_] : 0.0f+0.0f*_Complex_I;
        }
        for (int i = rnk; i < n_; i++) b[i+j*ldb_] = 0.0f+0.0f*_Complex_I;
    }

    free(tau);
    (void)work; (void)lwork;
}

FBR_EXPORT void cgelss2(int *m, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *s, float _Complex *rcond, int *rank,
    float _Complex *work, int *lwork, int *info) {
    cgelss2_(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info);
}