#include <blas_reference.h>
#include <math.h>

extern void zunmqr_(char *, char *, int *, int *, int *,
                    double _Complex *, int *, double _Complex *,
                    double _Complex *, int *, double _Complex *, int *, int *);
extern void zgerqf_(int *, int *, double _Complex *, int *,
                    double _Complex *, double _Complex *, int *, int *);

/* ZGGQRF - Generalized QR factorization: A=Q*R, B=Q*T*Z (double complex). */
LAPACK_KERNEL FBR_EXPORT void zggqrf_(int *n, int *m, int *p,
                                       double _Complex *a, int *lda, double _Complex *taua,
                                       double _Complex *b, int *ldb, double _Complex *taub,
                                       double _Complex *work, int *lwork, int *info) {
    const int nv   = *n;
    const int mv   = *m;
    const int pv   = *p;
    const int ldav = *lda;
    const int ldbv = *ldb;
    *info = 0;

    /* Step 1: QR of A (n×m) */
    int lw1 = -1;
    double _Complex wq;
    zgeqrf_(&nv, &mv, a, &ldav, taua, &wq, &lw1, info);
    if (*lwork == -1) { work[0] = wq; return; }
    int lws = *lwork;
    zgeqrf_(&nv, &mv, a, &ldav, taua, work, &lws, info);
    if (*info != 0) return;

    /* Step 2: Apply Q^H to B (n×p): B := Q^H * B */
    char side[2] = "L"; char trans[2] = "C";
    int k = (nv < mv) ? nv : mv;
    zunmqr_(side, trans, &nv, &pv, &k, a, &ldav, taua, b, &ldbv, work, &lws, info);
    if (*info != 0) return;

    /* Step 3: RQ factorization of the upper part of B */
    int nb = (nv < pv) ? nv : pv;
    zgerqf_(&nb, &pv, b, &ldbv, taub, work, &lws, info);
    (void)nv; (void)mv; (void)pv;
}
