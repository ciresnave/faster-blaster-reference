#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * DPORFSX - Compute error bounds and backward error estimates for
 * the solution to a symmetric positive definite linear system A*X=B.
 * Double precision version. Uses Cholesky factorization.
 */

extern void dsymm_(char *side, char *uplo, int *m, int *n, double *alpha, double *a, int *lda, double *b, int *ldb,
                   double *beta, double *c, int *ldc);

static int dporfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int dporfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

LAPACK_KERNEL FBR_EXPORT void dporfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        double *a, int *lda,
                                        double *af, int *ldaf,
                                        double *s,
                                        double *b, int *ldb,
                                        double *x, int *ldx,
                                        double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm,
                                        double *err_bnds_comp,
                                        int *nparams, double *params,
                                        double *work, double *rwork,
                                        int *info) {
    const int nv = *n;
    const int nrhsv = *nrhs;
    const int ldxv = *ldx;
    const int ldbv = *ldb;
    const int ldav = *lda;
    int min_leading;

    if (!uplo || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!dporfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!dporfsx_valid_equed(*equed)) {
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
        *info = -11;
        return;
    }
    if (*ldx < min_leading) {
        *info = -13;
        return;
    }

    (void)equed;
    (void)s;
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

    *rcond = 1.0;

    double *res = (double *)malloc(sizeof(double) * (size_t)(nv * nrhsv));
    if (!res) { *info = -1; return; }

    memcpy(res, b, sizeof(double) * (size_t)(nv * nrhsv));

    double alpha_val = -1.0, beta_val = 1.0;
    int lres = nv;
    dsymm_("L", uplo, &nv, &nrhsv, &alpha_val, a, lda, x, ldx, &beta_val, res, &lres);

    for (int j = 0; j < nrhsv; j++) {
        double rnorm = 0.0, xnorm = 0.0, bnorm = 0.0;
        for (int i = 0; i < nv; i++) {
            double ri = fabs(res[(size_t)i + (size_t)j * (size_t)nv]);
            double xi = fabs(x[(size_t)i + (size_t)j * (size_t)ldxv]);
            double bi = fabs(b[(size_t)i + (size_t)j * (size_t)ldbv]);
            if (ri > rnorm) { rnorm = ri; }
            if (xi > xnorm) { xnorm = xi; }
            if (bi > bnorm) { bnorm = bi; }
        }
        double anorm = 0.0;
        for (int i = 0; i < nv; i++) {
            double row = 0.0;
            for (int k = 0; k < nv; k++) {
                row += fabs(a[(size_t)k * (size_t)ldav + (size_t)i]);
            }
            if (row > anorm) { anorm = row; }
        }
        double denom = anorm * xnorm + bnorm;
        berr[j] = (denom > 0.0) ? rnorm / denom : 0.0;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = berr[j];
            err_bnds_comp[j] = berr[j];
        }
    }

    int solve_info = 0;
    dpotrs_(uplo, &nv, &nrhsv, af, ldaf, res, &lres, &solve_info);
    if (solve_info == 0) {
        for (int j = 0; j < nrhsv; j++) {
            for (int i = 0; i < nv; i++) {
                x[(size_t)i + (size_t)j * (size_t)ldxv] += res[(size_t)i + (size_t)j * (size_t)nv];
            }
        }
    }

    free(res);
    (void)work;
}
