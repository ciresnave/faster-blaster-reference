#include <blas_reference.h>
#include <math.h>

/* CGGHRD - Reduce complex (A,B) to Hessenberg-triangular form. */
LAPACK_KERNEL FBR_EXPORT void cgghrd_(const char *compq, const char *compz, int *n_ptr, int *ilo_ptr, int *ihi_ptr,
                                      float _Complex *A, int *lda_ptr, float _Complex *B, int *ldb_ptr,
                                      float _Complex *Q, int *ldq_ptr, float _Complex *Z, int *ldz_ptr, int *info) {
    int wantq;
    int wantz;
    int initq;
    int initz;

    if (!n_ptr || !info) return;
    int n = *n_ptr; *info = 0;
    wantq = (*compq == 'V' || *compq == 'v' || *compq == 'I' || *compq == 'i');
    wantz = (*compz == 'V' || *compz == 'v' || *compz == 'I' || *compz == 'i');
    initq = (*compq == 'I' || *compq == 'i');
    initz = (*compz == 'I' || *compz == 'i');
    if (!(*compq == 'N' || *compq == 'n' || wantq)) {
        *info = -1;
        return;
    }
    if (!(*compz == 'N' || *compz == 'n' || wantz)) {
        *info = -2;
        return;
    }
    if (n < 0) { *info = -3; return; }
    if (!ilo_ptr || !ihi_ptr || !lda_ptr || !ldb_ptr) return;
    int ilo = *ilo_ptr - 1, ihi = *ihi_ptr, lda = *lda_ptr, ldb = *ldb_ptr;
    int ldq = ldq_ptr ? *ldq_ptr : n, ldz = ldz_ptr ? *ldz_ptr : n;
    if (n == 0)
        return;
    if (initq && Q) { for (int j=0;j<n;j++) for (int i=0;i<n;i++) Q[i+j*ldq]=(i==j)?1.0f:0.0f; }
    if (initz && Z) { for (int j=0;j<n;j++) for (int i=0;i<n;i++) Z[i+j*ldz]=(i==j)?1.0f:0.0f; }
    for (int jcol=ilo; jcol<=ihi-2; jcol++) {
        for (int jrow=ihi-1; jrow>=jcol+2; jrow--) {
            float _Complex a=A[(jrow-1)+jcol*lda], b=A[jrow+jcol*lda];
            float nrm=hypotf(cabsf(a),cabsf(b)); float c; float _Complex s;
            if (nrm==0.0f){c=1.0f;s=0.0f;}
            else if (cabsf(a)==0.0f){c=0.0f;s=conjf(b)/cabsf(b);}
            else{c=cabsf(a)/nrm;s=c*b/a;}
            A[(jrow-1)+jcol*lda]=c*a+conjf(s)*b; A[jrow+jcol*lda]=0.0f;
            for (int jc=jcol+1;jc<n;jc++){float _Complex t1=A[(jrow-1)+jc*lda],t2=A[jrow+jc*lda];A[(jrow-1)+jc*lda]=c*t1+conjf(s)*t2;A[jrow+jc*lda]=-s*t1+c*t2;}
            for (int jc=jrow-1;jc<n;jc++){float _Complex t1=B[(jrow-1)+jc*ldb],t2=B[jrow+jc*ldb];B[(jrow-1)+jc*ldb]=c*t1+conjf(s)*t2;B[jrow+jc*ldb]=-s*t1+c*t2;}
            if (wantq&&Q){for(int i=0;i<n;i++){float _Complex t1=Q[i+(jrow-1)*ldq],t2=Q[i+jrow*ldq];Q[i+(jrow-1)*ldq]=c*t1+conjf(s)*t2;Q[i+jrow*ldq]=-s*t1+c*t2;}}
            float _Complex f=B[jrow+jrow*ldb],g=B[jrow+(jrow-1)*ldb];
            float nrm2=hypotf(cabsf(f),cabsf(g)); float c2; float _Complex s2;
            if (nrm2==0.0f){c2=1.0f;s2=0.0f;}
            else if (cabsf(f)==0.0f){c2=0.0f;s2=conjf(g)/cabsf(g);}
            else{c2=cabsf(f)/nrm2;s2=-c2*g/f;}
            B[jrow+(jrow-1)*ldb]=0.0f; B[jrow+jrow*ldb]=-conjf(s2)*g+c2*f;
            for (int i=0;i<jrow;i++){float _Complex t1=B[i+(jrow-1)*ldb],t2=B[i+jrow*ldb];B[i+(jrow-1)*ldb]=c2*t1+s2*t2;B[i+jrow*ldb]=-conjf(s2)*t1+c2*t2;}
            for (int i=0;i<n;i++){float _Complex t1=A[i+(jrow-1)*lda],t2=A[i+jrow*lda];A[i+(jrow-1)*lda]=c2*t1+s2*t2;A[i+jrow*lda]=-conjf(s2)*t1+c2*t2;}
            if (wantz&&Z){for(int i=0;i<n;i++){float _Complex t1=Z[i+(jrow-1)*ldz],t2=Z[i+jrow*ldz];Z[i+(jrow-1)*ldz]=c2*t1+s2*t2;Z[i+jrow*ldz]=-conjf(s2)*t1+c2*t2;}}
        }
    }
}
