#include <blas_reference.h>
#include <math.h>

/*
 * ZHERFSX - Improve the computed solution to a complex Hermitian system.
 * Reference: one step of iterative refinement using zhemm_ + zhetrs_.
 */
extern void zhemm_(char *side, char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double _Complex *beta, double _Complex *c, int *ldc);
extern void zhetrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                    int *ldb, int *info);

static int zherfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int zherfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

LAPACK_KERNEL FBR_EXPORT void zherfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda,
                                       double _Complex *af, int *ldaf, int *ipiv, double *s, double _Complex *b,
                                       int *ldb, double _Complex *x, int *ldx, double *rcond, double *berr,
                                       int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *n_params,
                                       double *params, double _Complex *work, double *rwork, int *info) {
    int nv = *n;
    int nrhsv = *nrhs;
    int ldav = *lda;
    int ldbv = *ldb;
    int ldxv = *ldx;
    int min_leading;
    double anorm = 0.0;

    if (!uplo || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!zherfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!zherfsx_valid_equed(*equed)) {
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
    (void)n_params;
    (void)params;
    (void)rwork;

    if (nv == 0 || nrhsv == 0) {
        *rcond = 1.0;
        for (int rhs = 0; rhs < nrhsv; ++rhs) {
            berr[rhs] = 0.0;
            if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
                err_bnds_norm[rhs] = 1.0;
                err_bnds_comp[rhs] = 1.0;
            }
        }
        return;
    }

    for (int i = 0; i < nv; ++i) {
        double row_sum = 0.0;

        for (int k = 0; k < nv; ++k) {
            row_sum += cabs(a[(k * ldav) + i]);
        }
        if (row_sum > anorm) {
            anorm = row_sum;
        }
    }

    *rcond = 1.0;

    for (int rhs = 0; rhs < nrhsv; ++rhs) {
        int rhs_res_offset = rhs * nv;
        int rhs_b_offset = rhs * ldbv;
        int rhs_x_offset = rhs * ldxv;
        double _Complex *res = &work[rhs_res_offset];
        double _Complex *bj = &b[rhs_b_offset];
        double _Complex *xj = &x[rhs_x_offset];
        double rnorm = 0.0;
        double xnorm = 0.0;
        double bnorm = 0.0;
        double denom;
        double _Complex alpha = (-1.0) + (0.0 * _Complex_I);
        double _Complex beta = 1.0 + (0.0 * _Complex_I);
        int one = 1;
        int lres = nv;
        int solve_info = 0;

        for (int i = 0; i < nv; ++i) {
            res[i] = bj[i];
        }

        zhemm_("L", uplo, &nv, &one, &alpha, a, lda, xj, ldx, &beta, res, &lres);

        for (int i = 0; i < nv; ++i) {
            const double residual_mag = cabs(res[i]);
            const double solution_mag = cabs(xj[i]);
            const double rhs_mag = cabs(bj[i]);

            if (residual_mag > rnorm) {
                rnorm = residual_mag;
            }
            if (solution_mag > xnorm) {
                xnorm = solution_mag;
            }
            if (rhs_mag > bnorm) {
                bnorm = rhs_mag;
            }
        }

        denom = (anorm * xnorm) + bnorm;
        berr[rhs] = (denom > 0.0) ? rnorm / denom : 0.0;
        err_bnds_norm[rhs] = berr[rhs];
        err_bnds_comp[rhs] = berr[rhs];

        zhetrs_(uplo, &nv, &one, af, ldaf, ipiv, res, &lres, &solve_info);
        if (solve_info != 0) {
            *info = solve_info;
            return;
        }

        for (int i = 0; i < nv; ++i) {
            xj[i] += res[i];
        }
    }
}
