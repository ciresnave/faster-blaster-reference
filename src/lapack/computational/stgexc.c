#include <blas_reference.h>
#include <math.h>

/* Swap adjacent 1x1 blocks at positions k,k+1 in real upper-quasi-triangular pair (S,P).
   Uses a Givens rotation. Does NOT handle 2x2 blocks (real Schur can have quasi-triangular
   2x2 blocks for complex-conjugate pairs; those are left in place). */
static void stgex2_(int k, int n, float *s, int lds, float *p, int ldp,
                    float *q, int ldq, float *z, int ldz, int wantq, int wantz) {
    /* Swap condition: f = P[k+1]*S[k] - S[k+1]*P[k]  (1x1 case, diagonal entries) */
    float f = p[(k+1)+(k+1)*ldp]*s[k+k*lds] - s[(k+1)+(k+1)*lds]*p[k+k*ldp];
    float g = p[(k+1)+(k+1)*ldp]*s[k+(k+1)*lds] - s[(k+1)+(k+1)*lds]*p[k+(k+1)*ldp];
    float h = hypotf(f, g);
    if (h < 1e-30f) return; /* eigenvalues agree, skip */

    /* Left Givens G = [[c, s]; [-s, c]] mapping [f;g] -> [h;0] */
    float c = f/h, sg = g/h; /* c,s for the Givens */

    /* Apply G from left to rows k, k+1 of S and P */
    for (int j = 0; j < n; j++) {
        float ts = s[k+j*lds], ts1 = s[(k+1)+j*lds];
        s[k+j*lds]     =  c*ts + sg*ts1;
        s[(k+1)+j*lds] = -sg*ts +  c*ts1;
        float tp = p[k+j*ldp], tp1 = p[(k+1)+j*ldp];
        p[k+j*ldp]     =  c*tp + sg*tp1;
        p[(k+1)+j*ldp] = -sg*tp +  c*tp1;
    }
    if (wantq && q) {
        for (int i = 0; i < n; i++) {
            float tq = q[i+k*ldq], tq1 = q[i+(k+1)*ldq];
            q[i+k*ldq]     =  c*tq + sg*tq1;
            q[i+(k+1)*ldq] = -sg*tq +  c*tq1;
        }
    }

    /* Right Givens H to restore upper triangular P: zero P[k+1,k]
       (P_new*H)[k+1,k] = P_new[k+1,k]*cv + P_new[k+1,k+1]*sv = 0
       cv = |P_new[k+1,k+1]|/rp, sv = -P_new[k+1,k]*cv/P_new[k+1,k+1] */
    float pk10 = p[(k+1)+k*ldp], pk11 = p[(k+1)+(k+1)*ldp];
    float rp = hypotf(pk10, pk11);
    float cv, sv;
    if (rp < 1e-30f) { cv = 1.0f; sv = 0.0f; }
    else { cv = fabsf(pk11)/rp; sv = (fabsf(pk11) > 1e-30f) ? -pk10*cv/pk11 : 0.0f; }

    for (int i = 0; i <= k+1; i++) {
        float ts = s[i+k*lds], ts1 = s[i+(k+1)*lds];
        s[i+k*lds]     = cv*ts + sv*ts1;
        s[i+(k+1)*lds] = -sv*ts + cv*ts1;
        float tp = p[i+k*ldp], tp1 = p[i+(k+1)*ldp];
        p[i+k*ldp]     = cv*tp + sv*tp1;
        p[i+(k+1)*ldp] = -sv*tp + cv*tp1;
    }
    p[(k+1)+k*ldp] = 0.0f;
    s[(k+1)+k*lds] = 0.0f;

    if (wantz && z) {
        for (int i = 0; i < n; i++) {
            float tz = z[i+k*ldz], tz1 = z[i+(k+1)*ldz];
            z[i+k*ldz]     = cv*tz + sv*tz1;
            z[i+(k+1)*ldz] = -sv*tz + cv*tz1;
        }
    }
}

/* STGEXC - Reorder real generalized Schur factorization (1x1 blocks only, reference). */
LAPACK_KERNEL FBR_EXPORT void stgexc_(int *wantq, int *wantz, int *n,
    float *a, int *lda, float *b, int *ldb,
    float *q, int *ldq, float *z, int *ldz,
    int *ifst, int *ilst, float *work, int *lwork, int *info) {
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
    while (here < dest) { stgex2_(here, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here++; }
    while (here > dest) { stgex2_(here-1, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here--; }
}

FBR_EXPORT void stgexc(int *wantq, int *wantz, int *n,
    float *a, int *lda, float *b, int *ldb,
    float *q, int *ldq, float *z, int *ldz,
    int *ifst, int *ilst, float *work, int *lwork, int *info) {
    stgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, work, lwork, info);
}