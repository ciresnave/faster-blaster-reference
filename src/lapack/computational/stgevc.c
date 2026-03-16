#include <blas_reference.h>
#include <math.h>

/* STGEVC - Compute generalized eigenvectors of (S,P) (real single precision).
   Reference: back-substitution for right eigenvectors, 1x1 block case. */
LAPACK_KERNEL FBR_EXPORT void stgevc_(char *side, char *howmny, int *select, int *n,
    const float *s, int *lds, const float *p, int *ldp, float *vl, int *ldvl,
    float *vr, int *ldvr, int *mm, int *m, float *work, int *info) {
    if (!n || !info) return;
    *info = 0;
    int n_ = *n;
    if (n_==0) { if (m) *m=0; return; }
    if (m) *m = n_;
    int lds_=*lds, ldp_=*ldp, ldvr_=ldvr?*ldvr:n_, ldvl_=ldvl?*ldvl:n_;
    int want_r = (*side=='R'||*side=='r'||*side=='B'||*side=='b');
    int want_l = (*side=='L'||*side=='l'||*side=='B'||*side=='b');
    (void)howmny; (void)select; (void)mm; (void)work;

    /* Right eigenvectors: (S - lambda*P)*x = 0, x[k]=1, back-substitution */
    if (want_r && vr) {
        for (int k=n_-1; k>=0; k--) {
            float sk=s[k+k*lds_], pk=p[k+k*ldp_];
            float lam_r = (fabsf(pk)>1e-30f) ? sk/pk : 0.0f;
            float lam_i = 0.0f; (void)lam_i;
            /* Set x[k]=1, solve upper part */
            for (int i=0; i<n_; i++) vr[i+k*ldvr_]=0.0f;
            vr[k+k*ldvr_] = 1.0f;
            for (int i=k-1; i>=0; i--) {
                float rhs=0.0f;
                for (int j=i+1; j<=k; j++) rhs+=(s[i+j*lds_]-lam_r*p[i+j*ldp_])*vr[j+k*ldvr_];
                float diag=s[i+i*lds_]-lam_r*p[i+i*ldp_];
                vr[i+k*ldvr_] = (fabsf(diag)>1e-30f) ? -rhs/diag : 0.0f;
            }
            /* Normalize */
            float norm=0.0f;
            for (int i=0;i<=k;i++) norm+=vr[i+k*ldvr_]*vr[i+k*ldvr_];
            norm=sqrtf(norm);
            if (norm>1e-30f) for(int i=0;i<=k;i++) vr[i+k*ldvr_]/=norm;
        }
    }
    /* Left eigenvectors: forward substitution */
    if (want_l && vl) {
        for (int k=0; k<n_; k++) {
            float sk=s[k+k*lds_], pk=p[k+k*ldp_];
            float lam_r=(fabsf(pk)>1e-30f)?sk/pk:0.0f;
            for (int i=0;i<n_;i++) vl[i+k*ldvl_]=0.0f;
            vl[k+k*ldvl_]=1.0f;
            for (int i=k+1;i<n_;i++) {
                float rhs=0.0f;
                for (int j=k;j<i;j++) rhs+=(s[j+i*lds_]-lam_r*p[j+i*ldp_])*vl[j+k*ldvl_];
                float diag=s[i+i*lds_]-lam_r*p[i+i*ldp_];
                vl[i+k*ldvl_]=(fabsf(diag)>1e-30f)?-rhs/diag:0.0f;
            }
            float norm=0.0f;
            for (int i=k;i<n_;i++) norm+=vl[i+k*ldvl_]*vl[i+k*ldvl_];
            norm=sqrtf(norm);
            if (norm>1e-30f) for(int i=k;i<n_;i++) vl[i+k*ldvl_]/=norm;
        }
    }
}

FBR_EXPORT void stgevc(char *side, char *howmny, int *select, int *n,
    const float *s, int *lds, const float *p, int *ldp, float *vl, int *ldvl,
    float *vr, int *ldvr, int *mm, int *m, float *work, int *info) {
    stgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}