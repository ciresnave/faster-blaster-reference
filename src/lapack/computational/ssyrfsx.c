#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void ssymm_(char *, char *, int *, int *, float *, float *, int *, float *, int *, float *, float *, int *);

static int ssyrfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int ssyrfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

/* SSYRFSX - Iterative refinement for float symmetric indefinite (one step). */
LAPACK_KERNEL FBR_EXPORT void ssyrfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        float *a, int *lda, float *af, int *ldaf,
                                        int *ipiv, float *s, float *b, int *ldb,
                                        float *x, int *ldx, float *rcond,
                                        float *berr, int *n_err_bnds, float *err_bnds_norm,
                                        float *err_bnds_comp, int *nparams, float *params,
                                        float *work, int *iwork, int *info) {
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
    if (!ssyrfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!ssyrfsx_valid_equed(*equed)) {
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

    (void)s;
    (void)nparams;
    (void)params;
    (void)iwork;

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

    float *r = (float*)malloc((size_t)nv * sizeof(float));
    if (!r) { *info = -1; return; }

    for (int j = 0; j < nrhsv; j++) {
        float *bj = b + (size_t)j * (size_t)ldbv;
        float *xj = x + (size_t)j * (size_t)ldxv;

        for (int i = 0; i < nv; i++) r[i] = bj[i];

        /* tmp = A*xj, then r = bj - tmp */
        float alpha = 1.0F, beta = 0.0F;
        int nv_   = nv;
        int one_  = 1;
        ssymm_("L", uplo, &nv_, &one_, &alpha, a, &ldav, xj, &nv_, &beta, r, &nv_);
        for (int i = 0; i < nv; i++) r[i] = bj[i] - r[i];

        /* solve A*dx = r */
        int nrhs1 = 1;
        ssytrs_(uplo, &nv_, &nrhs1, af, ldaf, ipiv, r, &nv_, info);
        if (*info != 0) break;
        for (int i = 0; i < nv; i++) xj[i] += r[i];

        /* backward error */
        float xnorm = 0.0F, bnorm = 0.0F;
        for (int i = 0; i < nv; i++) {
            if (fabsf(xj[i]) > xnorm) xnorm = fabsf(xj[i]);
            if (fabsf(bj[i]) > bnorm) bnorm = fabsf(bj[i]);
        }
        float rnorm = 0.0F;
        for (int i = 0; i < nv; i++)
            if (fabsf(r[i]) > rnorm) rnorm = fabsf(r[i]);
        berr[j] = (bnorm + xnorm > 0.0F) ? rnorm / (bnorm + xnorm) : 0.0F;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = berr[j];
            err_bnds_comp[j] = berr[j];
        }
        (void)ldxv;
    }
    *rcond = 1.0F;
    free(r);
    (void)work;
}
