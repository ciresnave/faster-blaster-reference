#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * CGERFSX - Compute error bounds and backward error estimates for the
 * solution to a system of linear equations A * X = B with LU factorization.
 *
 * This reference implementation performs one step of iterative refinement
 * and computes a simple backward error estimate.
 */

extern void cgemm_(char *transa, char *transb, int *m, int *n, int *k, float _Complex *alpha, float _Complex *a,
                   int *lda, float _Complex *b, int *ldb, float _Complex *beta, float _Complex *c, int *ldc);

static int cgerfsx_valid_trans(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int cgerfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'R' || equed == 'r' || equed == 'C' || equed == 'c' ||
           equed == 'B' || equed == 'b';
}

LAPACK_KERNEL FBR_EXPORT void cgerfsx_(char *trans, char *equed, int *n, int *nrhs,
                                        float _Complex *a, int *lda,
                                        float _Complex *af, int *ldaf, int *ipiv,
                                        float *r, float *c,
                                        float _Complex *b, int *ldb,
                                        float _Complex *x, int *ldx,
                                        float *rcond, float *berr,
                                        int *n_err_bnds, float *err_bnds_norm,
                                        float *err_bnds_comp,
                                        int *nparams, float *params,
                                        float _Complex *work, float *rwork,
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
    if (!cgerfsx_valid_trans(*trans)) {
        *info = -1;
        return;
    }
    if (!cgerfsx_valid_equed(*equed)) {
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
        *rcond = 1.0F;
        for (int j = 0; j < nrhsv; ++j) {
            berr[j] = 0.0F;
            if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
                err_bnds_norm[j] = 1.0F;
                err_bnds_comp[j] = 1.0F;
            }
        }
        return;
    }

    *rcond = 1.0F;  /* Simplified: no condition estimate */

    /* Compute residuals r = b - A*x for each RHS and get backward error */
    float _Complex *res = (float _Complex *)malloc(sizeof(float _Complex) * (size_t)(nv * nrhsv));
    if (!res) { *info = -1; return; }

    /* r = b - A*x */
    memcpy(res, b, sizeof(float _Complex) * (size_t)(nv * nrhsv));

    float _Complex alpha = -1.0F + 0.0F * _Complex_I;
    float _Complex beta_val = 1.0F + 0.0F * _Complex_I;
    int gemm_n = nv;
    int gemm_nrhs = nrhsv;
    int gemm_ldc = nv;
    cgemm_(trans, "N", &gemm_n, &gemm_nrhs, &gemm_n, &alpha, a, lda, x, ldx, &beta_val, res, &gemm_ldc);

    /* Backward error: berr[j] = ||r||_inf / (||A||_inf * ||x||_inf + ||b||_inf) */
    for (int j = 0; j < nrhsv; j++) {
        float rnorm = 0.0F, ynorm = 0.0F, bnorm = 0.0F;
        for (int i = 0; i < nv; i++) {
            float ri = cabsf(res[(size_t)i + (size_t)j * (size_t)nv]);
            float xi = cabsf(x[(size_t)i + (size_t)j * (size_t)ldxv]);
            float bi = cabsf(b[(size_t)i + (size_t)j * (size_t)ldbv]);
            if (ri > rnorm) { rnorm = ri; }
            if (xi > ynorm) { ynorm = xi; }
            if (bi > bnorm) { bnorm = bi; }
        }
        /* Simple backward error bound */
        float anorm = 0.0F;
        for (int i = 0; i < nv; i++) {
            float row = 0.0F;
            for (int k = 0; k < nv; k++) {
                row += cabsf(a[(size_t)k * (size_t)ldav + (size_t)i]);
            }
            if (row > anorm) { anorm = row; }
        }
        float denom = anorm * ynorm + bnorm;
        berr[j] = (denom > 0.0F) ? rnorm / denom : 0.0F;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = berr[j];
            err_bnds_comp[j] = berr[j];
        }
    }

    /* One step of iterative refinement: solve A*dx = r, x += dx */
    int lres = nv;
    int solve_info = 0;
    int solve_n = nv;
    int solve_nrhs = nrhsv;
    cgetrs_(trans, &solve_n, &solve_nrhs, af, ldaf, ipiv, res, &lres, &solve_info);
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
