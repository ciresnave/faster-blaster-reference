#include <blas_reference.h>
#include <math.h>

/* Helper: swap adjacent 1x1 blocks at positions k, k+1 in complex upper-tri pair (S,P).
   Uses complex Givens rotation G (left) then RQ to restore upper triangular form. */
static void ctgex2_(int k, int n, float _Complex *s, int lds,
                    float _Complex *p, int ldp,
                    float _Complex *q, int ldq,
                    float _Complex *z, int ldz,
                    int wantq, int wantz) {
    /* f = P[k+1,k+1]*S[k,k] - S[k+1,k+1]*P[k,k]  (swap condition) */
    /* g = P[k+1,k+1]*S[k,k+1] - S[k+1,k+1]*P[k,k+1] (off-diag involvement) */
    float _Complex f = p[(k+1)+(k+1)*ldp]*s[k+k*lds] - s[(k+1)+(k+1)*lds]*p[k+k*ldp];
    float _Complex g = p[(k+1)+(k+1)*ldp]*s[k+(k+1)*lds] - s[(k+1)+(k+1)*lds]*p[k+(k+1)*ldp];
    float h = hypotf(cabsf(f), cabsf(g));
    if (h < 1e-30f) return; /* eigenvalues agree, trivial */

    /* Left rotation G = [[a, b]; [-conj(b), conj(a)]] that maps [f;g] -> [r;0]:
       a = |f|/h (real positive), b = conj(g)*conj(f/|f|)/h = conj(g)*f/|f|/h... */
    float af = cabsf(f), ag = cabsf(g);
    float _Complex a_rot = (af > 1e-30f) ? (af / h) + 0.0f*_Complex_I : 1.0f + 0.0f*_Complex_I;
    /* b = conj(g) * sign(f) / h, sign(f) = f/|f| */
    float _Complex signf = (af > 1e-30f) ? f / af : 1.0f + 0.0f*_Complex_I;
    float _Complex b_rot = conjf(g) * signf / h;
    (void)ag;

    /* Apply G from left to rows k, k+1 of S and P (all cols) */
    for (int j = 0; j < n; j++) {
        float _Complex ts = s[k + j*lds], ts1 = s[(k+1) + j*lds];
        s[k + j*lds]     = a_rot*ts  + b_rot*ts1;
        s[(k+1) + j*lds] = -conjf(b_rot)*ts + conjf(a_rot)*ts1;
        float _Complex tp = p[k + j*ldp], tp1 = p[(k+1) + j*ldp];
        p[k + j*ldp]     = a_rot*tp  + b_rot*tp1;
        p[(k+1) + j*ldp] = -conjf(b_rot)*tp + conjf(a_rot)*tp1;
    }
    if (wantq && q) {
        for (int i = 0; i < n; i++) {
            float _Complex tq = q[i + k*ldq], tq1 = q[i + (k+1)*ldq];
            q[i + k*ldq]     = conjf(a_rot)*tq - b_rot*tq1;
            q[i + (k+1)*ldq] = conjf(b_rot)*tq + a_rot*tq1;
        }
    }

    /* Right rotation H to restore upper triangular P (zero P[k+1,k]).
       Find cv (real), sv (complex): H=[[cv, -conj(sv)]; [sv, cv]]
       cv*P_new[k+1,k] - conj(sv)*P_new[k+1,k+1] = 0 ... use P col instead:
       (P_new*H)[k+1,k] = P_new[k+1,k]*cv + P_new[k+1,k+1]*sv = 0
       cv = |P_new[k+1,k+1]|/rp, sv = -P_new[k+1,k]*cv/P_new[k+1,k+1] */
    float _Complex pk10 = p[(k+1) + k*ldp], pk11 = p[(k+1) + (k+1)*ldp];
    float rp = hypotf(cabsf(pk10), cabsf(pk11));
    float cv; float _Complex sv;
    if (rp < 1e-30f) { cv = 1.0f; sv = 0.0f + 0.0f*_Complex_I; }
    else {
        cv = cabsf(pk11) / rp;
        sv = (cabsf(pk11) > 1e-30f) ? -pk10 * cv / pk11 : 0.0f + 0.0f*_Complex_I;
    }

    /* Apply H to cols k, k+1 of S and P (all rows 0..k+1) */
    for (int i = 0; i <= k+1; i++) {
        float _Complex ts = s[i + k*lds], ts1 = s[i + (k+1)*lds];
        s[i + k*lds]     = cv*ts  + sv*ts1;
        s[i + (k+1)*lds] = -conjf(sv)*ts + cv*ts1;
        float _Complex tp = p[i + k*ldp], tp1 = p[i + (k+1)*ldp];
        p[i + k*ldp]     = cv*tp  + sv*tp1;
        p[i + (k+1)*ldp] = -conjf(sv)*tp + cv*tp1;
    }
    /* Force sub-diagonal to zero */
    p[(k+1) + k*ldp] = 0.0f + 0.0f*_Complex_I;
    s[(k+1) + k*lds] = 0.0f + 0.0f*_Complex_I;

    if (wantz && z) {
        for (int i = 0; i < n; i++) {
            float _Complex tz = z[i + k*ldz], tz1 = z[i + (k+1)*ldz];
            z[i + k*ldz]     = cv*tz  + sv*tz1;
            z[i + (k+1)*ldz] = -conjf(sv)*tz + cv*tz1;
        }
    }
}

/* CTGEXC - Reorder complex Schur factorization: move eigenvalue from ifst to ilst. */
LAPACK_KERNEL FBR_EXPORT void ctgexc_(int *wantq, int *wantz, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *q, int *ldq, float _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    if (!n || !info) return;
    *info = 0;
    int n_ = *n, wq = wantq ? *wantq : 0, wz = wantz ? *wantz : 0;
    if (n_ <= 1 || !ifst || !ilst) return;
    int here = *ifst - 1; /* 0-based */
    int dest = *ilst - 1;
    if (here < 0 || here >= n_ || dest < 0 || dest >= n_) { *info = -11; return; }
    if (here == dest) return;
    int lds = *lda, ldp = *ldb;
    int ldq_ = (q && ldq) ? *ldq : n_, ldz_ = (z && ldz) ? *ldz : n_;
    while (here < dest) { ctgex2_(here, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here++; }
    while (here > dest) { ctgex2_(here-1, n_, a, lds, b, ldp, q, ldq_, z, ldz_, wq, wz); here--; }
}

FBR_EXPORT void ctgexc(int *wantq, int *wantz, int *n,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *q, int *ldq, float _Complex *z, int *ldz,
    int *ifst, int *ilst, int *info) {
    ctgexc_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, ifst, ilst, info);
}