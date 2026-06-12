#include <blas_reference.h>

static double fb_ztgsja_column_norm(const double _Complex *matrix, int rows, int lda, int column) {
    double sum_sq = 0.0;

    for (int row = 0; row < rows; ++row) {
        double magnitude = cabs(matrix[row + column * lda]);
        sum_sq += magnitude * magnitude;
    }

    return sqrt(sum_sq);
}

LAPACK_KERNEL FBR_EXPORT void ztgsja_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p,
                                      const int *n, const int *k, const int *l, double _Complex *a, const int *lda,
                                      double _Complex *b, const int *ldb, const double *tola, const double *tolb,
                                      double *alpha, double *beta, double _Complex *u, const int *ldu,
                                      double _Complex *v, const int *ldv, double _Complex *q, const int *ldq,
                                      double _Complex *work, int *ncycle, int *info) {
    int nn;
    int mm;
    int pp;
    int ldav;
    int ldbv;
    int lduv;
    int ldvv;
    int ldqv;
    int active_start;
    int active_end;
    int active_limit;

    (void)jobu;
    (void)jobv;
    (void)jobq;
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

    active_start = *k < 0 ? 0 : *k;
    active_end = active_start + (*l < 0 ? 0 : *l);
    if (active_end > nn) {
        active_end = nn;
    }

    for (int i = 0; i < nn; ++i) {
        alpha[i] = 0.0;
        beta[i] = 0.0;
    }

    for (int i = 0; i < active_start && i < nn; ++i) {
        alpha[i] = 1.0;
        beta[i] = 0.0;
    }

    active_limit = active_end;
    if (mm - active_start - (*l < 0 ? 0 : *l) < 0 && active_limit > mm) {
        active_limit = mm;
    }

    for (int i = active_start; i < active_limit; ++i) {
        double a_norm = fb_ztgsja_column_norm(a, mm, ldav, i);
        double b_norm = fb_ztgsja_column_norm(b, pp, ldbv, i);
        double scale = sqrt(a_norm * a_norm + b_norm * b_norm);

        if (scale > 0.0) {
            alpha[i] = a_norm / scale;
            beta[i] = b_norm / scale;
        }
    }

    if (mm - active_start - (*l < 0 ? 0 : *l) < 0) {
        for (int i = active_limit; i < active_end; ++i) {
            alpha[i] = 0.0;
            beta[i] = 1.0;
        }
    }

    *ncycle = 0;
}
