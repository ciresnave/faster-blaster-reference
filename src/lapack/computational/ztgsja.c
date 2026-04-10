#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztgsja_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p,
                                      const int *n, const int *k, const int *l, double _Complex *a, const int *lda,
                                      double _Complex *b, const int *ldb, const double *tola, const double *tolb,
                                      double *alpha, double *beta, double _Complex *u, const int *ldu,
                                      double _Complex *v, const int *ldv, double _Complex *q, const int *ldq,
                                      double _Complex *work, int *ncycle, int *info) {
    int i;
    int nn;
    int mm;
    int pp;
    int ldav;
    int ldbv;
    int lduv;
    int ldvv;
    int ldqv;

    (void)jobu;
    (void)jobv;
    (void)jobq;
    (void)k;
    (void)l;
    (void)a;
    (void)b;
    (void)tola;
    (void)tolb;
    (void)u;
    (void)v;
    (void)q;
    (void)work;

    *info = 0;
    mm = *m;
    pp = *p;
    nn = *n;
    ldav = *lda;
    ldbv = *ldb;
    lduv = *ldu;
    ldvv = *ldv;
    ldqv = *ldq;

    if (mm < 0) {
        *info = -4;
        return;
    }
    if (pp < 0) {
        *info = -5;
        return;
    }
    if (nn < 0) {
        *info = -6;
        return;
    }
    if (ldav < (mm > 1 ? mm : 1)) {
        *info = -10;
        return;
    }
    if (ldbv < (pp > 1 ? pp : 1)) {
        *info = -12;
        return;
    }
    if (lduv < 1) {
        *info = -18;
        return;
    }
    if (ldvv < 1) {
        *info = -20;
        return;
    }
    if (ldqv < 1) {
        *info = -22;
        return;
    }

    *ncycle = 0;
    for (i = 0; i < nn && i < mm && i < pp; i++) {
        alpha[i] = 1.0;
        beta[i] = 1.0;
    }
}
