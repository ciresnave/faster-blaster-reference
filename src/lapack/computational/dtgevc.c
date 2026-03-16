#include <blas_reference.h>
#include <math.h>

/* DTGEVC - Compute double real generalized eigenvectors of (S,P). Back-substitution, 1x1 blocks. */
LAPACK_KERNEL FBR_EXPORT void dtgevc_(char *side, char *howmny, int *select, int *n,
    const double *s, int *lds, const double *p, int *ldp, double *vl, int *ldvl,
    double *vr, int *ldvr, int *mm, int *m, double *work, int *info) {
    if (!n || !info) return;
    *info = 0;
    int n_=*n;
    if (n_==0){if(m)*m=0;return;}
    if (m)*m=n_;
    int lds_=*lds, ldp_=*ldp, ldvr_=ldvr?*ldvr:n_, ldvl_=ldvl?*ldvl:n_;
    int want_r=(*side=='R'||*side=='r'||*side=='B'||*side=='b');
    int want_l=(*side=='L'||*side=='l'||*side=='B'||*side=='b');
    (void)howmny;(void)select;(void)mm;(void)work;
    if (want_r&&vr) {
        for (int k=n_-1;k>=0;k--) {
            double sk=s[k+k*lds_],pk=p[k+k*ldp_];
            double lam=(fabs(pk)>1e-300)?sk/pk:0.0;
            for(int i=0;i<n_;i++)vr[i+k*ldvr_]=0.0;
            vr[k+k*ldvr_]=1.0;
            for(int i=k-1;i>=0;i--){
                double rhs=0.0;
                for(int j=i+1;j<=k;j++)rhs+=(s[i+j*lds_]-lam*p[i+j*ldp_])*vr[j+k*ldvr_];
                double diag=s[i+i*lds_]-lam*p[i+i*ldp_];
                vr[i+k*ldvr_]=(fabs(diag)>1e-300)?-rhs/diag:0.0;
            }
            double norm=0.0;
            for(int i=0;i<=k;i++)norm+=vr[i+k*ldvr_]*vr[i+k*ldvr_];
            norm=sqrt(norm);
            if(norm>1e-300)for(int i=0;i<=k;i++)vr[i+k*ldvr_]/=norm;
        }
    }
    if (want_l&&vl) {
        for (int k=0;k<n_;k++) {
            double sk=s[k+k*lds_],pk=p[k+k*ldp_];
            double lam=(fabs(pk)>1e-300)?sk/pk:0.0;
            for(int i=0;i<n_;i++)vl[i+k*ldvl_]=0.0;
            vl[k+k*ldvl_]=1.0;
            for(int i=k+1;i<n_;i++){
                double rhs=0.0;
                for(int j=k;j<i;j++)rhs+=(s[j+i*lds_]-lam*p[j+i*ldp_])*vl[j+k*ldvl_];
                double diag=s[i+i*lds_]-lam*p[i+i*ldp_];
                vl[i+k*ldvl_]=(fabs(diag)>1e-300)?-rhs/diag:0.0;
            }
            double norm=0.0;
            for(int i=k;i<n_;i++)norm+=vl[i+k*ldvl_]*vl[i+k*ldvl_];
            norm=sqrt(norm);
            if(norm>1e-300)for(int i=k;i<n_;i++)vl[i+k*ldvl_]/=norm;
        }
    }
}
FBR_EXPORT void dtgevc(char *side, char *howmny, int *select, int *n,
    const double *s, int *lds, const double *p, int *ldp, double *vl, int *ldvl,
    double *vr, int *ldvr, int *mm, int *m, double *work, int *info) {
    dtgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}