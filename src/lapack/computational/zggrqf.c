#include <blas_reference.h>
#include <math.h>

extern void zgerqf_(int *, int *, double _Complex *, int *,
                    double _Complex *, double _Complex *, int *, int *);
extern void zunmrq_(char *, char *, int *, int *, int *,
                    double _Complex *, int *, double _Complex *,
                    double _Complex *, int *, double _Complex *, int *, int *);

/* ZGGRQF - Generalized RQ factorization: A=R*Q, B=Z*T*Q (double complex). */
LAPACK_KERNEL FBR_EXPORT void zggrqf_(int *m, int *p, int *n,
                                       double _Complex *a, int *lda, double _Complex *taua,
                                       double _Complex *b, int *ldb, double _Complex *taub,
                                       double _Complex *work, int *lwork, int *info) {
    const int mv   = *m;
    const int pv   = *p;
    const int nv   = *n;
    const int ldav = *lda;
    const int ldbv = *ldb;
    *info = 0;

    /* Step 1: RQ of A (m×n) */
    int lw1 = -1;
    double _Complex wq;
    zgerqf_(&mv, &nv, a, &ldav, taua, &wq, &lw1, info);
    if (*lwork == -1) { work[0] = wq; return; }
    int lws = *lwork;
    zgerqf_(&mv, &nv, a, &ldav, taua, work, &lws, info);
    if (*info != 0) return;

    /* Step 2: Apply Q^H to B (p×n): B := B * Q^H */
    char side[2] = "R"; char trans[2] = "C";
    int k = (mv < nv) ? mv : nv;
    zunmrq_(side, trans, &pv, &nv, &k, a, &ldav, taua, b, &ldbv, work, &lws, info);
    if (*info != 0) return;

    /* Step 3: QR factorization of the right part of B */
    int nb = (pv < nv) ? pv : nv;
    int col_offset_b = nv - nb;
    double _Complex *bl = b + (size_t)col_offset_b * (size_t)ldbv;
    zgeqrf_(&pv, &nb, bl, &ldbv, taub, work, &lws, info);
    (void)mv; (void)pv; (void)nv;
}
