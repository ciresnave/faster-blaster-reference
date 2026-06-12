#include <blas_reference.h>
#include <math.h>

static int zsyrfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int zsyrfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

/*
 * ZSYRFSX - Improve the computed solution to a complex symmetric (non-
 * Hermitian) system and provide error bounds.
 * Reference: one step of iterative refinement using zsymm_ + zsytrs_.
 */
LAPACK_KERNEL FBR_EXPORT void zsyrfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda,
                                       double _Complex *af, int *ldaf, int *ipiv, double *s, double _Complex *b,
                                       int *ldb, double _Complex *x, int *ldx, double *rcond, double *berr,
                                       int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *n_params,
                                       double *params, double _Complex *work, double *rwork, int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldav  = *lda;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;
    int min_leading;

    if (!uplo || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!zsyrfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!zsyrfsx_valid_equed(*equed)) {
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
        *info = -12;
        return;
    }
    if (*ldx < min_leading) {
        *info = -14;
        return;
    }

    if (nv == 0 || nrhsv == 0) {
        *rcond = 1.0;
        for (int j = 0; j < nrhsv; j++) {
            berr[j] = 0.0;
            if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
                err_bnds_norm[j] = 1.0;
                err_bnds_comp[j] = 1.0;
            }
        }
        return;
    }

    extern void zsytrs_(char *, int *, int *, double _Complex *, int *,
                        int *, double _Complex *, int *, int *);
    extern void zsymm_(char *, char *, int *, int *, double _Complex *,
                       double _Complex *, int *, double _Complex *, int *,
                       double _Complex *, double _Complex *, int *);

    for (int j = 0; j < nrhsv; j++) {
        double _Complex *xj = x + (size_t)j * (size_t)ldxv;
        double _Complex *bj = b + (size_t)j * (size_t)ldbv;

        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex beta  = 0.0 + 0.0 * _Complex_I;
        int one = 1;
        zsymm_("L", uplo, &nv, &one, &alpha, a, lda, xj, &ldxv, &beta, work, &nv);
        for (int i = 0; i < nv; i++) work[i] = bj[i] - work[i];

        zsytrs_(uplo, &nv, &one, af, ldaf, ipiv, work, &nv, info);
        if (*info != 0) return;

        double errj = 0.0;
        for (int i = 0; i < nv; i++) {
            double ri = cabs(work[i]);
            double bi = cabs(bj[i]);
            double xi = cabs(xj[i]);
            double e  = ri / (bi + 1e-300 + xi);
            if (e > errj) errj = e;
        }
        berr[j] = errj;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = errj;
            err_bnds_comp[j] = errj;
        }

        for (int i = 0; i < nv; i++) xj[i] += work[i];
    }

    *rcond = 1.0;

    (void)ldav;
    (void)ldbv;
    (void)s;
    (void)n_params; (void)params; (void)rwork;
}
