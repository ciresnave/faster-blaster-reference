#include <blas_reference.h>
#include <math.h>

static int csyrfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int csyrfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

/*
 * CSYRFSX - Improve the computed solution to a complex symmetric (non-
 * Hermitian) system and provide error bounds.
 *
 * Reference implementation performs one step of iterative refinement.
 */
LAPACK_KERNEL FBR_EXPORT void csyrfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda,
                                       float _Complex *af, int *ldaf, int *ipiv, float *s, float _Complex *b, int *ldb,
                                       float _Complex *x, int *ldx, float *rcond, float *berr, int *n_err_bnds,
                                       float *err_bnds_norm, float *err_bnds_comp, int *n_params, float *params,
                                       float _Complex *work, float *rwork, int *info) {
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
    if (!csyrfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!csyrfsx_valid_equed(*equed)) {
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
        *rcond = 1.0F;
        for (int j = 0; j < nrhsv; j++) {
            berr[j] = 0.0F;
            if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
                err_bnds_norm[j] = 1.0F;
                err_bnds_comp[j] = 1.0F;
            }
        }
        return;
    }

    /* Forward declarations for LAPACK helpers */
    extern void csytrs_(char *, int *, int *, float _Complex *, int *,
                        int *, float _Complex *, int *, int *);
    extern void csymm_(char *, char *, int *, int *, float _Complex *,
                       float _Complex *, int *, float _Complex *, int *,
                       float _Complex *, float _Complex *, int *);

    /* One step of iterative refinement for each RHS */
    for (int j = 0; j < nrhsv; j++) {
        float _Complex *xj = x + (size_t)j * (size_t)ldxv;
        float _Complex *bj = b + (size_t)j * (size_t)ldbv;

        /* Compute residual: work = A*xj */
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex beta  = 0.0F + 0.0F * _Complex_I;
        int one = 1;
        csymm_("L", uplo, &nv, &one, &alpha, a, lda, xj, &ldxv, &beta, work, &nv);
        /* work = bj - A*xj */
        for (int i = 0; i < nv; i++) work[i] = bj[i] - work[i];

        /* Solve A * dx = work using factored form */
        csytrs_(uplo, &nv, &one, af, ldaf, ipiv, work, &nv, info);
        if (*info != 0) return;

        /* Backward error */
        float errj = 0.0F;
        for (int i = 0; i < nv; i++) {
            float ri = cabsf(work[i]);
            float bi = cabsf(bj[i]);
            float xi = cabsf(xj[i]);
            float e  = ri / (bi + 1e-30F + xi);
            if (e > errj) errj = e;
        }
        berr[j] = errj;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = errj;
            err_bnds_comp[j] = errj;
        }

        /* Update solution */
        for (int i = 0; i < nv; i++) xj[i] += work[i];
    }

    *rcond = 1.0F;

    (void)ldav;
    (void)ldbv;
    (void)s;
    (void)n_params; (void)params; (void)rwork;
}
