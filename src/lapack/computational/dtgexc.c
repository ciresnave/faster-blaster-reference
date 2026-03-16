#include <blas_reference.h>
#include <math.h>

static void dtgex2_(int k, int n, double *s, int lds, double *p, int ldp,
                    double *q, int ldq, double *z, int ldz, int wantq, int wantz) {
    double f = p[(k+1)+(k+1)*ldp]*s[k+k*lds] - s[(k+1)+(k+1)*lds]*p[k+k*ldp];
    double g = p[(k+1)+(k+1)*ldp]*s[k+(k+1)*lds] - s[(k+1)+(k+1)*lds]*p[k+(k+1)*ldp];
    double h = hypot(f, g);
    if (h < 1e-300) return;
    double c = f/h, sg = g/h;

    for (int j = 0; j < n; j++) {
        double ts = s[k+j*lds], ts1 = s[(k+1)+j*lds];
        s[k+j*lds]     =  c*ts + sg*ts1;
        s[(k+1)+j*lds] = -sg*ts +  c*ts1;
        double tp = p[k+j*ldp], tp1 = p[(k+1)+j*ldp];
        p[k+j*ldp]     =  c*tp + sg*tp1;
        p[(k+1)+j*ldp] = -sg*tp +  c*tp1;
    }
    if (wantq && q) {
        for (int i = 0; i < n; i++) {
            double tq = q[i+k*ldq], tq1 = q[i+(k+1)*ldq];
            q[i+k*ldq]     =  c*tq + sg*tq1;
            q[i+(k+1)*ldq] = -sg*tq +  c*tq1;
        }
    }

    double pk10 = p[(k+1)+k*ldp], pk11 = p[(k+1)+(k+1)*ldp];
    double rp = hypot(pk10, pk11);
    double cv, sv;
    if (rp < 1e-300) { cv = 1.0; sv = 0.0; }
    else { cv = fabs(pk11)/rp; sv = (fabs(pk11) > 1e-300) ? -pk10*cv/pk11 : 0.0; }

    for (int i = 0; i <= k+1; i++) {
        double ts = s[i+k*lds], ts1 = s[i+(k+1)*lds];
        s[i+k*lds]     = cv*ts + sv*ts1;
        s[i+(k+1)*lds] = -sv*ts + cv*ts1;
        double tp = p[i+k*ldp], tp1 = p[i+(k+1)*ldp];
        p[i+k*ldp]     = cv*tp + sv*tp1;
        p[i+(k+1)*ldp] = -sv*tp + cv*tp1;
    }
    p[(k+1)+k*ldp] = 0.0;
    s[(k+1)+k*lds] = 0.0;

    if (wantz && z) {
        for (int i = 0; i < n; i++) {
            double tz = z[i+k*ldz], tz1 = z[i+(k+1)*ldz];
            z[i+k*ldz]     = cv*tz + sv*tz1;
            z[i+(k+1)*ldz] = -sv*tz + cv*tz1;
        }
    }
}

/* DTGEXC - Reorder real double generalized Schur factorization (1x1 blocks only). */
LAPACK_KERNEL FBR_EXPORT void dtgexc_(int *wantq, int *wantz, int *n,
    double *a, int *lda, double *b, int *ldb,
    double *q, int *ldq, double *z, int *ldz,
    int *ifst, int *ilst, double *work, int *lwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)work; (void)lwork;
    int n_ = *n, wq = wantq ? *wantq : 0, wz = wantz ? *wantz : 0;
    if (n_ <= 1 || !ifst || !ilst) return;
    int here = *ifst - 1, dest = *ilst - 1;
    if (here < 0 || here >= n_ || dest < 0 || dest >= n_) { *info = -11; return; }
    if (here == dest) return;
    int lds = *lda, ldp = *ldb;
    int ldq_ = (q && ldq) ? *ldq : n_, ldz_ = (z && ldz) ? *ldz : n_;
    while (here < dest) { dtgex2_(here, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here++; }
    while (here > dest) { dtgex2_(here-1, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here--; }
}

FBR_EXPORT void dtgexc(int *wantq, int *wantz, int *n,
    double *a, int *lda, double *b, int *ldb,
    double *q, int *ldq, double *z, int *ldz,
    int *ifst, int *ilst, double *work, int *lwork, int *info) {
    dtgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}