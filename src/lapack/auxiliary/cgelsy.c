#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/* CGELSY - Least-squares solver via Householder QR with column pivoting (complex single).
   Solves min||b - A*x|| or minimum-norm x for underdetermined systems.
   Reference: simplified QR without full pivoting search (pivot by largest column norm). */
FBR_EXPORT void cgelsy_(int *m, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    int *jpvt, float _Complex *rcond, int *rank,
    float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !nrhs || !info) return;
    *info = 0;
    int m_ = *m, n_ = *n, nrhs_ = *nrhs, lda_ = *lda, ldb_ = *ldb;
    if (m_ < 0 || n_ < 0 || nrhs_ < 0) { *info = -1; return; }
    if (rank) *rank = 0;
    if (m_ == 0 || n_ == 0) { (void)work; (void)lwork; return; }
    /* Threshold for rank determination */
    float thresh = (rcond && crealf(*rcond) > 0.0f) ? crealf(*rcond) : 1e-6f;

    int mn = m_ < n_ ? m_ : n_;
    float _Complex *tau = (float _Complex *)malloc((size_t)mn * sizeof(float _Complex));
    if (!tau) { *info = -12; return; }

    /* Column norms for pivoting */
    float *cnorms = (float *)malloc((size_t)n_ * sizeof(float));
    if (!cnorms) { free(tau); *info = -12; return; }
    for (int j = 0; j < n_; j++) {
        float s = 0.0f;
        for (int i = 0; i < m_; i++) s += cabsf(a[i+j*lda_]) * cabsf(a[i+j*lda_]);
        cnorms[j] = s;
    }

    /* Householder QR with column pivoting */
    for (int k = 0; k < mn; k++) {
        /* Find pivot: column with largest norm among k..n-1 */
        int piv = k;
        for (int j = k+1; j < n_; j++) if (cnorms[j] > cnorms[piv]) piv = j;
        /* Swap cols k and piv */
        if (piv != k) {
            int tmp = jpvt ? jpvt[k] : k; if (jpvt) { jpvt[k] = jpvt[piv]; jpvt[piv] = tmp; }
            float ts = cnorms[k]; cnorms[k] = cnorms[piv]; cnorms[piv] = ts;
            for (int i = 0; i < m_; i++) {
                float _Complex tv = a[i+k*lda_]; a[i+k*lda_] = a[i+piv*lda_]; a[i+piv*lda_] = tv;
            }
        }
        /* Householder reflector for col k, rows k..m-1 */
        float _Complex akk = a[k+k*lda_];
        float nrm = 0.0f;
        for (int i = k; i < m_; i++) nrm += cabsf(a[i+k*lda_]) * cabsf(a[i+k*lda_]);
        nrm = sqrtf(nrm);
        if (nrm < 1e-30f) { tau[k] = 0.0f+0.0f*_Complex_I; continue; }
        float _Complex u = akk + (cabsf(akk) > 0 ? akk/cabsf(akk) : 1.0f+0.0f*_Complex_I) * nrm;
        tau[k] = u / nrm;
        a[k+k*lda_] = -conjf(akk/cabsf(akk)) * nrm;
        if (cabsf(u) > 1e-30f) for (int i = k+1; i < m_; i++) a[i+k*lda_] /= u;
        /* Apply to cols k+1..n-1 and B */
        for (int j = k+1; j < n_; j++) {
            float _Complex dot = conjf(tau[k]) * a[k+j*lda_];
            for (int i = k+1; i < m_; i++) dot += conjf(a[i+k*lda_]) * a[i+j*lda_];
            a[k+j*lda_] -= tau[k]*conjf(dot);
            for (int i = k+1; i < m_; i++) a[i+j*lda_] -= a[i+k*lda_]*conjf(dot);
        }
        for (int j = 0; j < nrhs_; j++) {
            float _Complex dot = conjf(tau[k]) * b[k+j*ldb_];
            for (int i = k+1; i < m_; i++) dot += conjf(a[i+k*lda_]) * b[i+j*ldb_];
            b[k+j*ldb_] -= tau[k]*conjf(dot);
            for (int i = k+1; i < m_; i++) b[i+j*ldb_] -= a[i+k*lda_]*conjf(dot);
        }
        /* Update column norms */
        for (int j = k+1; j < n_; j++) cnorms[j] -= cabsf(a[k+j*lda_])*cabsf(a[k+j*lda_]);
    }

    /* Determine rank from diagonal of R */
    float r0 = cabsf(a[0+0*lda_]);
    int rnk = 0;
    for (int k = 0; k < mn; k++) {
        if (cabsf(a[k+k*lda_]) >= thresh * r0) rnk++;
        else break;
    }
    if (rank) *rank = rnk;

    /* Back-substitution: solve R(1:rnk,1:rnk)*x = b(1:rnk,:) */
    for (int j = 0; j < nrhs_; j++) {
        for (int i = rnk-1; i >= 0; i--) {
            float _Complex s = b[i+j*ldb_];
            for (int l = i+1; l < rnk; l++) s -= a[i+l*lda_] * b[l+j*ldb_];
            b[i+j*ldb_] = (cabsf(a[i+i*lda_]) > 1e-30f) ? s / a[i+i*lda_] : 0.0f+0.0f*_Complex_I;
        }
        /* Zero out rows rnk..n-1 (underdetermined) */
        for (int i = rnk; i < n_; i++) b[i+j*ldb_] = 0.0f+0.0f*_Complex_I;
    }

    free(tau); free(cnorms);
    (void)work; (void)lwork;
}

FBR_EXPORT void cgelsy(int *m, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    int *jpvt, float _Complex *rcond, int *rank,
    float _Complex *work, int *lwork, int *info) {
    cgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
}