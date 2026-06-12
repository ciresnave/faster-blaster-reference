#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void zgemv_(char *, int *, int *, double _Complex *, double _Complex *, int *, double _Complex *, int *,
                   double _Complex *, double _Complex *, int *);

static int zgerfsx_valid_trans(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int zgerfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'R' || equed == 'r' || equed == 'C' || equed == 'c' ||
           equed == 'B' || equed == 'b';
}

/* ZGERFSX - Iterative refinement for double complex general (one step). */
LAPACK_KERNEL FBR_EXPORT void zgerfsx_(char *trans, char *equed, int *n, int *nrhs,
                                        double _Complex *a, int *lda,
                                        double _Complex *af, int *ldaf, int *ipiv,
                                        double *r, double *c,
                                        double _Complex *b, int *ldb,
                                        double _Complex *x, int *ldx,
                                        double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm,
                                        double *err_bnds_comp, int *nparams,
                                        double *params, double _Complex *work,
                                        double *rwork, int *info) {
    const int nv = *n;
    const int nrhsv = *nrhs;
    const int ldav = *lda;
    const int ldafv = *ldaf;
    const int ldbv = *ldb;
    const int ldxv = *ldx;
    int min_leading;

    if (!trans || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!zgerfsx_valid_trans(*trans)) {
        *info = -1;
        return;
    }
    if (!zgerfsx_valid_equed(*equed)) {
        *info = -2;
        return;
    }
    if (nv < 0) {
        *info = -3;
        return;
    }
    if (nrhsv < 0) {
        *info = -4;
        return;
    }
    if (*lda < min_leading) {
        *info = -6;
        return;
    }
    if (*ldaf < min_leading) {
        *info = -8;
        return;
    }
    if (*ldb < min_leading) {
        *info = -13;
        return;
    }
    if (*ldx < min_leading) {
        *info = -15;
        return;
    }

    (void)equed;
    (void)r;
    (void)c;
    (void)nparams;
    (void)params;
    (void)rwork;

    if (nv == 0 || nrhsv == 0) {
        *rcond = 1.0;
        for (int j = 0; j < nrhsv; ++j) {
            berr[j] = 0.0;
            if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
                err_bnds_norm[j] = 1.0;
                err_bnds_comp[j] = 1.0;
            }
        }
        return;
    }

    /* Keep parity with the simpler CGERFSX implementation until a full
       condition estimator is wired in for the complex-double path. */
    *rcond = 1.0;

    double _Complex *res = (double _Complex*)malloc((size_t)nv * sizeof(double _Complex));
    if (!res) { *info = -1; return; }

    double _Complex one_c  = 1.0 + 0.0 * _Complex_I;
    double _Complex neg1_c = -1.0 + 0.0 * _Complex_I;

    for (int j = 0; j < nrhsv; j++) {
        double _Complex *bj  = b  + (size_t)j * (size_t)ldbv;
        double _Complex *xj  = x  + (size_t)j * (size_t)ldxv;

        /* res = b - A*x */
        for (int i = 0; i < nv; i++) res[i] = bj[i];

        double _Complex m1 = -1.0 + 0.0 * _Complex_I, p1 = 1.0 + 0.0 * _Complex_I;
        int one_i = 1;
        int nv_   = nv;
        int lda_work = ldav;
        zgemv_(trans, &nv_, &nv_, &m1, a, &lda_work, xj, &one_i, &p1, res, &one_i);

        /* solve A*dx = res */
        int nrhs1 = 1;
        int ldaf_work = ldafv;
        int solve_ldb = nv;
        zgetrs_(trans, &nv_, &nrhs1, af, &ldaf_work, ipiv, res, &solve_ldb, info);
        if (*info != 0) break;
        for (int i = 0; i < nv; i++) xj[i] += res[i];

        /* backward error */
        double rnorm = 0.0, xbnorm = 0.0;
        for (int i = 0; i < nv; i++) {
            double rv = cabs(res[i]);
            double bv = cabs(bj[i]) + cabs(xj[i]);
            if (rv > rnorm) rnorm = rv;
            if (bv > xbnorm) xbnorm = bv;
        }
        berr[j] = (xbnorm > 0.0) ? rnorm / xbnorm : 0.0;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = berr[j];
            err_bnds_comp[j] = berr[j];
        }
        (void)one_c; (void)neg1_c;
    }
    free(res);
    (void)work;
}
