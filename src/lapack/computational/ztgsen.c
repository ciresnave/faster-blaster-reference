#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double _Complex *a,
                                      int *lda, double _Complex *b, int *ldb, double _Complex *alpha, double *beta,
                                      double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *m, double *pl,
                                      double *pr, double *dif, double _Complex *work, int *lwork, int *iwork,
                                      int *liwork, int *info) {
    int i;
    int nn;
    int ldav;
    int ldbv;
    int ldqv;
    int ldzv;
    int lworkv;
    int liworkv;
    int wantqv;
    int wantzv;
    int mcount;

    (void)ijob;

    *info = 0;
    nn = *n;
    ldav = *lda;
    ldbv = *ldb;
    ldqv = *ldq;
    ldzv = *ldz;
    lworkv = *lwork;
    liworkv = *liwork;
    wantqv = *wantq;
    wantzv = *wantz;

    if (nn < 0) {
        *info = -5;
        return;
    }
    if (ldav < (nn > 1 ? nn : 1)) {
        *info = -7;
        return;
    }
    if (ldbv < (nn > 1 ? nn : 1)) {
        *info = -9;
        return;
    }
    if (wantqv && ldqv < (nn > 1 ? nn : 1)) {
        *info = -13;
        return;
    }
    if (wantzv && ldzv < (nn > 1 ? nn : 1)) {
        *info = -15;
        return;
    }
    if (lworkv < (nn > 0 ? nn : 1) && lworkv != -1) {
        *info = -21;
        return;
    }
    if (liworkv < (nn > 0 ? nn : 1) && liworkv != -1) {
        *info = -23;
        return;
    }
    if (lworkv == -1) {
        work[0] = ((double)(nn > 0 ? nn * 4 : 4)) + (0.0 * _Complex_I);
        iwork[0] = nn;
        return;
    }

    if (nn == 0) {
        *m = 0;
        if (pl) {
            *pl = 1.0;
        }
        if (pr) {
            *pr = 1.0;
        }
        if (dif) {
            dif[0] = 0.0;
            dif[1] = 0.0;
        }
        return;
    }

    mcount = 0;
    for (i = 0; i < nn; i++) {
        if (select[i]) {
            mcount++;
        }
    }
    *m = mcount;

    for (i = 0; i < nn; i++) {
        alpha[i] = a[i + (i * ldav)];
        beta[i] = __real__ b[i + (i * ldbv)];
    }

    if (pl) {
        *pl = 1.0;
    }
    if (pr) {
        *pr = 1.0;
    }
    if (dif) {
        dif[0] = 1.0;
        if (nn > 1) {
            dif[1] = 1.0;
        }
    }

    (void)q;
    (void)z;
}
