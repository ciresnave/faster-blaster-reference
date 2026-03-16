#include <blas_reference.h>
#include <math.h>

static void ztgex2_(int k, int n, double _Complex *s, int lds,
                    double _Complex *p, int ldp,
                    double _Complex *q, int ldq,
                    double _Complex *z, int ldz,
                    int wantq, int wantz) {
    double _Complex f = p[(k+1)+(k+1)*ldp]*s[k+k*lds] - s[(k+1)+(k+1)*lds]*p[k+k*ldp];
    double _Complex g = p[(k+1)+(k+1)*ldp]*s[k+(k+1)*lds] - s[(k+1)+(k+1)*lds]*p[k+(k+1)*ldp];
    double h = hypot(cabs(f), cabs(g));
    if (h < 1e-300) return;
    double af = cabs(f);
    double _Complex a_rot = (af > 1e-300) ? (af/h)+0.0*_Complex_I : 1.0+0.0*_Complex_I;
    double _Complex signf = (af > 1e-300) ? f/af : 1.0+0.0*_Complex_I;
    double _Complex b_rot = conj(g)*signf/h;

    for (int j = 0; j < n; j++) {
        double _Complex ts = s[k+j*lds], ts1 = s[(k+1)+j*lds];
        s[k+j*lds]     = a_rot*ts  + b_rot*ts1;
        s[(k+1)+j*lds] = -conj(b_rot)*ts + conj(a_rot)*ts1;
        double _Complex tp = p[k+j*ldp], tp1 = p[(k+1)+j*ldp];
        p[k+j*ldp]     = a_rot*tp  + b_rot*tp1;
        p[(k+1)+j*ldp] = -conj(b_rot)*tp + conj(a_rot)*tp1;
    }
    if (wantq && q) {
        for (int i = 0; i < n; i++) {
            double _Complex tq = q[i+k*ldq], tq1 = q[i+(k+1)*ldq];
            q[i+k*ldq]     = conj(a_rot)*tq - b_rot*tq1;
            q[i+(k+1)*ldq] = conj(b_rot)*tq + a_rot*tq1;
        }
    }

    double _Complex pk10 = p[(k+1)+k*ldp], pk11 = p[(k+1)+(k+1)*ldp];
    double rp = hypot(cabs(pk10), cabs(pk11));
    double cv; double _Complex sv;
    if (rp < 1e-300) { cv = 1.0; sv = 0.0+0.0*_Complex_I; }
    else {
        cv = cabs(pk11)/rp;
        sv = (cabs(pk11) > 1e-300) ? -pk10*cv/pk11 : 0.0+0.0*_Complex_I;
    }

    for (int i = 0; i <= k+1; i++) {
        double _Complex ts = s[i+k*lds], ts1 = s[i+(k+1)*lds];
        s[i+k*lds]     = cv*ts  + sv*ts1;
        s[i+(k+1)*lds] = -conj(sv)*ts + cv*ts1;
        double _Complex tp = p[i+k*ldp], tp1 = p[i+(k+1)*ldp];
        p[i+k*ldp]     = cv*tp  + sv*tp1;
        p[i+(k+1)*ldp] = -conj(sv)*tp + cv*tp1;
    }
    p[(k+1)+k*ldp] = 0.0+0.0*_Complex_I;
    s[(k+1)+k*lds] = 0.0+0.0*_Complex_I;

    if (wantz && z) {
        for (int i = 0; i < n; i++) {
            double _Complex tz = z[i+k*ldz], tz1 = z[i+(k+1)*ldz];
            z[i+k*ldz]     = cv*tz  + sv*tz1;
            z[i+(k+1)*ldz] = -conj(sv)*tz + cv*tz1;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void ztgexc_(int *wantq, int *wantz, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *q, int *ldq, double _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    if (!n || !info) return;
    *info = 0;
    int n_ = *n, wq = wantq ? *wantq : 0, wz = wantz ? *wantz : 0;
    if (n_ <= 1 || !ifst || !ilst) return;
    int here = *ifst - 1, dest = *ilst - 1;
    if (here < 0 || here >= n_ || dest < 0 || dest >= n_) { *info = -11; return; }
    if (here == dest) return;
    int lds = *lda, ldp = *ldb;
    int ldq_ = (q && ldq) ? *ldq : n_, ldz_ = (z && ldz) ? *ldz : n_;
    while (here < dest) { ztgex2_(here, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here++; }
    while (here > dest) { ztgex2_(here-1, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here--; }
}

FBR_EXPORT void ztgexc(int *wantq, int *wantz, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *q, int *ldq, double _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    ztgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}