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

extern void cgemm_(char *transa, char *transb, int *m, int *n, int *k,
                   float _Complex *alpha, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float _Complex *beta,
                   float _Complex *c, int *ldc);
extern void cgetrs_(char *trans, int *n, int *nrhs, float _Complex *a,
                    int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);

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
    *info = 0;
    const int nv = *n;
    const int nrhsv = *nrhs;
    const int ldxv = *ldx;
    const int ldbv = *ldb;
    const int ldav = *lda;
    (void)equed; (void)r; (void)c;
    (void)n_err_bnds; (void)err_bnds_norm; (void)err_bnds_comp;
    (void)nparams; (void)params; (void)rwork;

    if (nv <= 0 || nrhsv <= 0) { *rcond = 1.0F; return; }

    *rcond = 1.0F;  /* Simplified: no condition estimate */

    /* Compute residuals r = b - A*x for each RHS and get backward error */
    float _Complex *res = (float _Complex *)malloc(sizeof(float _Complex) * (size_t)(nv * nrhsv));
    if (!res) { *info = -1; return; }

    /* r = b - A*x */
    memcpy(res, b, sizeof(float _Complex) * (size_t)(nv * nrhsv));

    float _Complex alpha = -1.0F + 0.0F * _Complex_I;
    float _Complex beta_val = 1.0F + 0.0F * _Complex_I;
    cgemm_(trans, "N", &nv, &nrhsv, &nv, &alpha, a, lda, x, ldx, &beta_val, res, &nv);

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
    }

    /* One step of iterative refinement: solve A*dx = r, x += dx */
    int lres = nv;
    int solve_info = 0;
    cgetrs_(trans, &nv, &nrhsv, af, ldaf, ipiv, res, &lres, &solve_info);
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
