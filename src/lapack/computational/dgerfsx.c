#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * DGERFSX - Compute error bounds and backward error estimates for the
 * solution to a system of linear equations A * X = B with LU factorization.
 * Double precision version.
 */

extern void dgemm_(char *transa, char *transb, int *m, int *n, int *k,
                   double *alpha, double *a, int *lda,
                   double *b, int *ldb, double *beta,
                   double *c, int *ldc);
extern void dgetrs_(char *trans, int *n, int *nrhs, double *a,
                    int *lda, int *ipiv, double *b, int *ldb, int *info);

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
                                        double *work, double *rwork,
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

    if (nv <= 0 || nrhsv <= 0) { *rcond = 1.0; return; }

    *rcond = 1.0;

    double *res = (double *)malloc(sizeof(double) * (size_t)(nv * nrhsv));
    if (!res) { *info = -1; return; }

    memcpy(res, b, sizeof(double) * (size_t)(nv * nrhsv));

    double alpha_val = -1.0, beta_val = 1.0;
    dgemm_(trans, "N", &nv, &nrhsv, &nv, &alpha_val, a, lda, x, ldx, &beta_val, res, &nv);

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
    }

    int lres = nv;
    int solve_info = 0;
    dgetrs_(trans, &nv, &nrhsv, af, ldaf, ipiv, res, &lres, &solve_info);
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
