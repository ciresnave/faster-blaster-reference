#include <blas_reference.h>
#include <math.h>

/* ZTGEVC - Compute generalized eigenvectors from complex double Schur form (S,P).
   Back-substitution: for each eigenvalue lam_k = S[k,k]/P[k,k],
   right eigenvector satisfies (S - lam_k*P)*x = 0 with x[k]=1 by back-sub. */
LAPACK_KERNEL FBR_EXPORT void ztgevc_(char *side, char *howmny, int *select, int *n,
    const double _Complex *s, int *lds, const double _Complex *p, int *ldp,
    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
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

    if (want_r && vr) {
        for (int k = n_-1; k >= 0; k--) {
            double _Complex sk = s[k+k*lds_], pk = p[k+k*ldp_];
            double _Complex lam = (cabs(pk) > 1e-300) ? sk/pk : 0.0+0.0*_Complex_I;
            for (int i = 0; i < n_; i++) vr[i+k*ldvr_] = 0.0+0.0*_Complex_I;
            vr[k+k*ldvr_] = 1.0+0.0*_Complex_I;
            for (int i = k-1; i >= 0; i--) {
                double _Complex rhs = 0.0+0.0*_Complex_I;
                for (int j = i+1; j <= k; j++)
                    rhs += (s[i+j*lds_] - lam*p[i+j*ldp_]) * vr[j+k*ldvr_];
                double _Complex diag = s[i+i*lds_] - lam*p[i+i*ldp_];
                vr[i+k*ldvr_] = (cabs(diag) > 1e-300) ? -rhs/diag : 0.0+0.0*_Complex_I;
            }
            double norm = 0.0;
            for (int i = 0; i <= k; i++) norm += cabs(vr[i+k*ldvr_]);
            if (norm > 1e-300) for (int i = 0; i <= k; i++) vr[i+k*ldvr_] /= norm;
        }
    }

    if (want_l && vl) {
        for (int k = 0; k < n_; k++) {
            double _Complex sk = s[k+k*lds_], pk = p[k+k*ldp_];
            double _Complex lam = (cabs(pk) > 1e-300) ? sk/pk : 0.0+0.0*_Complex_I;
            for (int i = 0; i < n_; i++) vl[i+k*ldvl_] = 0.0+0.0*_Complex_I;
            vl[k+k*ldvl_] = 1.0+0.0*_Complex_I;
            for (int i = k+1; i < n_; i++) {
                double _Complex rhs = 0.0+0.0*_Complex_I;
                for (int j = k; j < i; j++)
                    rhs += conj(s[j+i*lds_] - lam*p[j+i*ldp_]) * vl[j+k*ldvl_];
                double _Complex diag = conj(s[i+i*lds_] - lam*p[i+i*ldp_]);
                vl[i+k*ldvl_] = (cabs(diag) > 1e-300) ? -rhs/diag : 0.0+0.0*_Complex_I;
            }
            double norm = 0.0;
            for (int i = k; i < n_; i++) norm += cabs(vl[i+k*ldvl_]);
            if (norm > 1e-300) for (int i = k; i < n_; i++) vl[i+k*ldvl_] /= norm;
        }
    }
}

FBR_EXPORT void ztgevc(char *side, char *howmny, int *select, int *n,
    const double _Complex *s, int *lds, const double _Complex *p, int *ldp,
    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    ztgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}