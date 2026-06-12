#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * CHERFSX - Compute error bounds and backward error estimates for the
 * solution to a Hermitian indefinite system A * X = B using Bunch-Kaufman
 * factorization.
 *
 * This reference implementation computes simple backward error estimates.
 */

extern void chemm_(char *side, char *uplo, int *m, int *n,
                   float _Complex *alpha, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float _Complex *beta,
                   float _Complex *c, int *ldc);
extern void chetrs_(char *uplo, int *n, int *nrhs, float _Complex *a,
                    int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);

static int cherfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int cherfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

LAPACK_KERNEL FBR_EXPORT void cherfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        float _Complex *a, int *lda,
                                        float _Complex *af, int *ldaf, int *ipiv,
                                        float *s,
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

    if (!uplo || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!cherfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!cherfsx_valid_equed(*equed)) {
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

    (void)equed;
    (void)s;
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

    /* Compute residuals r = b - A*x for each RHS */
    float _Complex *res = (float _Complex *)malloc(sizeof(float _Complex) * (size_t)(nv * nrhsv));
    if (!res) { *info = -1; return; }

    memcpy(res, b, sizeof(float _Complex) * (size_t)(nv * nrhsv));

    /* r = b - A*x using chemm (Hermitian matrix times general matrix) */
    float _Complex alpha = -1.0F + 0.0F * _Complex_I;
    float _Complex beta_val = 1.0F + 0.0F * _Complex_I;
    int hemm_n = nv;
    int hemm_nrhs = nrhsv;
    int lres = nv;
    chemm_("L", uplo, &hemm_n, &hemm_nrhs, &alpha, a, lda, x, ldx, &beta_val, res, &lres);

    /* Backward error for each RHS */
    for (int j = 0; j < nrhsv; j++) {
        float rnorm = 0.0F, xnorm = 0.0F, bnorm = 0.0F;
        for (int i = 0; i < nv; i++) {
            float ri = cabsf(res[(size_t)i + (size_t)j * (size_t)nv]);
            float xi = cabsf(x[(size_t)i + (size_t)j * (size_t)ldxv]);
            float bi = cabsf(b[(size_t)i + (size_t)j * (size_t)ldbv]);
            if (ri > rnorm) { rnorm = ri; }
            if (xi > xnorm) { xnorm = xi; }
            if (bi > bnorm) { bnorm = bi; }
        }
        float anorm = 0.0F;
        for (int i = 0; i < nv; i++) {
            float row = 0.0F;
            for (int k = 0; k < nv; k++) {
                row += cabsf(a[(size_t)k * (size_t)ldav + (size_t)i]);
            }
            if (row > anorm) { anorm = row; }
        }
        float denom = anorm * xnorm + bnorm;
        berr[j] = (denom > 0.0F) ? rnorm / denom : 0.0F;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = berr[j];
            err_bnds_comp[j] = berr[j];
        }
    }

    /* One step of iterative refinement */
    int solve_info = 0;
    int solve_n = nv;
    int solve_nrhs = nrhsv;
    chetrs_(uplo, &solve_n, &solve_nrhs, af, ldaf, ipiv, res, &lres, &solve_info);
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
