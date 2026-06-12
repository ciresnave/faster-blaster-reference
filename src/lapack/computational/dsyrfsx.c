#include <blas_reference.h>
#include <math.h>

static int dsyrfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int dsyrfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

/* DSYRFSX - Iterative refinement for real symmetric (non-Hermitian) system. */
LAPACK_KERNEL FBR_EXPORT void dsyrfsx_(char *uplo, char *equed, int *n, int *nrhs, double *a, int *lda, double *af,
                                       int *ldaf, int *ipiv, double *s, double *b, int *ldb, double *x, int *ldx,
                                       double *rcond, double *berr, int *n_err_bnds, double *err_bnds_norm,
                                       double *err_bnds_comp, int *n_params, double *params, double *work, int *iwork,
                                       int *info) {
    int nv = *n;
    int nrhsv = *nrhs;
    int ldav = *lda;
    int ldbv = *ldb;
    int ldxv = *ldx;
    int min_leading;

    if (!uplo || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!dsyrfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!dsyrfsx_valid_equed(*equed)) {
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
        for (int j = 0; j < nrhsv; ++j) {
            berr[j] = 0.0;
            if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
                err_bnds_norm[j] = 1.0;
                err_bnds_comp[j] = 1.0;
            }
        }
        return;
    }

    extern void dsymm_(char *, char *, int *, int *, double *, double *, int *,
                       double *, int *, double *, double *, int *);

    double *tmp = work;
    for (int j = 0; j < nrhsv; j++) {
        double *xj = x + (size_t)j * (size_t)ldxv;
        double *bj = b + (size_t)j * (size_t)ldbv;
        double alpha = 1.0, beta = 0.0;
        int one = 1;
        dsymm_("L", uplo, &nv, &one, &alpha, a, &ldav, xj, &ldxv, &beta, tmp, &nv);
        for (int i = 0; i < nv; i++) tmp[i] = bj[i] - tmp[i];
        dsytrs_(uplo, &nv, &one, af, ldaf, ipiv, tmp, &nv, info);
        if (*info != 0) return;
        double errj = 0.0;
        for (int i = 0; i < nv; i++) {
            double e = fabs(tmp[i]) / (fabs(bj[i]) + 1e-300 + fabs(xj[i]));
            if (e > errj) errj = e;
        }
        berr[j] = errj;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = errj;
            err_bnds_comp[j] = errj;
        }
        for (int i = 0; i < nv; i++) xj[i] += tmp[i];
    }
    *rcond = 1.0;
    (void)s;
    (void)n_params;
    (void)params;
    (void)iwork;
}
