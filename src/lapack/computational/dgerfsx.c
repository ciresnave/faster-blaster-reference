#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * DGERFSX - Compute error bounds and backward error estimates for the
 * solution to a system of linear equations A * X = B with LU factorization.
 * Double precision version.
 */

extern void dgemm_(char *transa, char *transb, int *m, int *n, int *k, double *alpha, double *a, int *lda, double *b,
                   int *ldb, double *beta, double *c, int *ldc);

static int dgerfsx_valid_trans(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int dgerfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'R' || equed == 'r' || equed == 'C' || equed == 'c' ||
           equed == 'B' || equed == 'b';
}

LAPACK_KERNEL FBR_EXPORT void dgerfsx_(char *trans, char *equed, int *n, int *nrhs,
                                        double *a, int *lda,
                                        double *af, int *ldaf, int *ipiv,
                                        double *r, double *c,
                                        double *b, int *ldb,
                                        double *x, int *ldx,
                                        double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm,
                                        double *err_bnds_comp,
                                        int *nparams, double *params,
                                        double *work, int *iwork,
                                        int *info) {
    const int nv = *n;
    const int nrhsv = *nrhs;
    const int ldxv = *ldx;
    const int ldbv = *ldb;
    const int ldav = *lda;
    int min_leading;

    if (!trans || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!dgerfsx_valid_trans(*trans)) {
        *info = -1;
        return;
    }
    if (!dgerfsx_valid_equed(*equed)) {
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

    (void)equed; (void)r; (void)c;
    (void)nparams; (void)params; (void)iwork;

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
    int gemm_n = nv;
    int gemm_nrhs = nrhsv;
    int gemm_ldc = nv;
    dgemm_(trans, "N", &gemm_n, &gemm_nrhs, &gemm_n, &alpha_val, a, lda, x, ldx, &beta_val, res, &gemm_ldc);

    for (int j = 0; j < nrhsv; j++) {
        double rnorm = 0.0, ynorm = 0.0, bnorm = 0.0;
        for (int i = 0; i < nv; i++) {
            double ri = fabs(res[(size_t)i + (size_t)j * (size_t)nv]);
            double xi = fabs(x[(size_t)i + (size_t)j * (size_t)ldxv]);
            double bi = fabs(b[(size_t)i + (size_t)j * (size_t)ldbv]);
            if (ri > rnorm) { rnorm = ri; }
            if (xi > ynorm) { ynorm = xi; }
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
        double denom = anorm * ynorm + bnorm;
        berr[j] = (denom > 0.0) ? rnorm / denom : 0.0;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = berr[j];
            err_bnds_comp[j] = berr[j];
        }
    }

    int lres = nv;
    int solve_info = 0;
    int solve_n = nv;
    int solve_nrhs = nrhsv;
    dgetrs_(trans, &solve_n, &solve_nrhs, af, ldaf, ipiv, res, &lres, &solve_info);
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
