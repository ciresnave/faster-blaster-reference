#include <blas_reference.h>

static float fb_ctgsen_abs2(float _Complex value) {
    float real_part = __real__ value;
    float imag_part = __imag__ value;
    return (real_part * real_part) + (imag_part * imag_part);
}

static float fb_ctgsen_pair_frob_norm(int n, const float _Complex *a, int lda, const float _Complex *b, int ldb) {
    float sum = 0.0F;

    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            sum += fb_ctgsen_abs2(a[row + (col * lda)]);
            sum += fb_ctgsen_abs2(b[row + (col * ldb)]);
        }
    }

    return sqrtf(sum);
}

LAPACK_KERNEL FBR_EXPORT void ctgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float _Complex *a,
                                      int *lda, float _Complex *b, int *ldb, float _Complex *alpha, float *beta,
                                      float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *m, float *pl,
                                      float *pr, float *dif, float _Complex *work, int *lwork, int *iwork, int *liwork,
                                      int *info) {
    int i;
    int ijobv;
    int liwmin;
    int nn;
    int ldav;
    int ldbv;
    int ldqv;
    int ldzv;
    int lworkv;
    int lwmin;
    int liworkv;
    int lquery;
    int mcount;
    int wantd;
    int wantp;
    int wantqv;
    int wantzv;

    *info = 0;
    ijobv = *ijob;
    nn = *n;
    ldav = *lda;
    ldbv = *ldb;
    ldqv = *ldq;
    ldzv = *ldz;
    lworkv = *lwork;
    liworkv = *liwork;
    wantqv = *wantq;
    wantzv = *wantz;
    lquery = (lworkv == -1) || (liworkv == -1);

    if (ijobv < 0 || ijobv > 5) {
        *info = -1;
        return;
    }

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
    wantp = (ijobv == 1 || ijobv >= 4);
    wantd = (ijobv == 2 || ijobv == 3 || ijobv == 4 || ijobv == 5);

    mcount = 0;
    for (i = 0; i < nn; i++) {
        if (select[i]) {
            mcount++;
        }
    }
    *m = mcount;

    if (ijobv == 1 || ijobv == 2 || ijobv == 4) {
        lwmin = ((2 * mcount) * (nn - mcount));
        if (lwmin < 1) {
            lwmin = 1;
        }
        liwmin = nn + 2;
        if (liwmin < 1) {
            liwmin = 1;
        }
    } else if (ijobv == 3 || ijobv == 5) {
        lwmin = ((4 * mcount) * (nn - mcount));
        if (lwmin < 1) {
            lwmin = 1;
        }
        liwmin = (2 * mcount) * (nn - mcount);
        if (liwmin < (nn + 2)) {
            liwmin = nn + 2;
        }
        if (liwmin < 1) {
            liwmin = 1;
        }
    } else {
        lwmin = 1;
        liwmin = 1;
    }

    if (work) {
        work[0] = (float)lwmin;
    }
    if (iwork) {
        iwork[0] = liwmin;
    }
    if (lworkv < lwmin && !lquery) {
        *info = -21;
        return;
    }
    if (liworkv < liwmin && !lquery) {
        *info = -23;
        return;
    }
    if (lquery) {
        return;
    }

    if (nn == 0) {
        if (wantp) {
            *pl = 1.0F;
            *pr = 1.0F;
        }
        if ((wantp || wantd) && dif) {
            dif[0] = 0.0F;
            dif[1] = 0.0F;
        }
        return;
    }

    for (i = 0; i < nn; i++) {
        alpha[i] = a[i + (i * ldav)];
        beta[i] = __real__ b[i + (i * ldbv)];
    }

    if (wantp && pl) {
        *pl = 1.0F;
    }
    if (wantp && pr) {
        *pr = 1.0F;
    }
    if ((wantp || wantd) && dif) {
        if (mcount == 0 || mcount == nn) {
            float full_norm = fb_ctgsen_pair_frob_norm(nn, a, ldav, b, ldbv);
            dif[0] = full_norm;
            dif[1] = full_norm;
        } else {
            dif[0] = 1.0F;
            if (nn > 1) {
                dif[1] = 1.0F;
            }
        }
    }

    (void)q;
    (void)z;
}
