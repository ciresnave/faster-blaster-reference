#include <blas_reference.h>
#include <math.h>

/* CTGEVC - Compute generalized eigenvectors from complex single Schur form (S,P).
   Back-substitution: for each eigenvalue lam_k = S[k,k]/P[k,k],
   right eigenvector satisfies (S - lam_k*P)*x = 0 with x[k]=1 by back-sub. */
LAPACK_KERNEL FBR_EXPORT void ctgevc_(char *side, char *howmny, int *select, int *n,
    const float _Complex *s, int *lds, const float _Complex *p, int *ldp,
    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    int n_ = *n;
    if (n_ == 0) { if (m) *m = 0; return; }
    if (m) *m = n_;
    int lds_ = *lds, ldp_ = *ldp;
    int ldvr_ = (vr && ldvr) ? *ldvr : n_;
    int ldvl_ = (vl && ldvl) ? *ldvl : n_;
    int want_r = (*side=='R'||*side=='r'||*side=='B'||*side=='b');
    int want_l = (*side=='L'||*side=='l'||*side=='B'||*side=='b');
    (void)howmny; (void)select; (void)mm; (void)work; (void)rwork;

    /* Right eigenvectors: back-substitution from bottom */
    if (want_r && vr) {
        for (int k = n_-1; k >= 0; k--) {
            float _Complex sk = s[k+k*lds_], pk = p[k+k*ldp_];
            float _Complex lam = (cabsf(pk) > 1e-30f) ? sk/pk : 0.0f+0.0f*_Complex_I;
            for (int i = 0; i < n_; i++) vr[i+k*ldvr_] = 0.0f+0.0f*_Complex_I;
            vr[k+k*ldvr_] = 1.0f+0.0f*_Complex_I;
            for (int i = k-1; i >= 0; i--) {
                float _Complex rhs = 0.0f+0.0f*_Complex_I;
                for (int j = i+1; j <= k; j++)
                    rhs += (s[i+j*lds_] - lam*p[i+j*ldp_]) * vr[j+k*ldvr_];
                float _Complex diag = s[i+i*lds_] - lam*p[i+i*ldp_];
                vr[i+k*ldvr_] = (cabsf(diag) > 1e-30f) ? -rhs/diag : 0.0f+0.0f*_Complex_I;
            }
            /* normalize */
            float norm = 0.0f;
            for (int i = 0; i <= k; i++) norm += cabsf(vr[i+k*ldvr_]);
            if (norm > 1e-30f) for (int i = 0; i <= k; i++) vr[i+k*ldvr_] /= norm;
        }
    }

    /* Left eigenvectors: forward substitution from top */
    if (want_l && vl) {
        for (int k = 0; k < n_; k++) {
            float _Complex sk = s[k+k*lds_], pk = p[k+k*ldp_];
            float _Complex lam = (cabsf(pk) > 1e-30f) ? sk/pk : 0.0f+0.0f*_Complex_I;
            for (int i = 0; i < n_; i++) vl[i+k*ldvl_] = 0.0f+0.0f*_Complex_I;
            vl[k+k*ldvl_] = 1.0f+0.0f*_Complex_I;
            for (int i = k+1; i < n_; i++) {
                float _Complex rhs = 0.0f+0.0f*_Complex_I;
                for (int j = k; j < i; j++)
                    rhs += conjf(s[j+i*lds_] - lam*p[j+i*ldp_]) * vl[j+k*ldvl_];
                float _Complex diag = conjf(s[i+i*lds_] - lam*p[i+i*ldp_]);
                vl[i+k*ldvl_] = (cabsf(diag) > 1e-30f) ? -rhs/diag : 0.0f+0.0f*_Complex_I;
            }
            float norm = 0.0f;
            for (int i = k; i < n_; i++) norm += cabsf(vl[i+k*ldvl_]);
            if (norm > 1e-30f) for (int i = k; i < n_; i++) vl[i+k*ldvl_] /= norm;
        }
    }
}

FBR_EXPORT void ctgevc(char *side, char *howmny, int *select, int *n,
    const float _Complex *s, int *lds, const float _Complex *p, int *ldp,
    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    ctgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}