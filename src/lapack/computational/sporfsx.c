#include <blas_reference.h>
#include <math.h>

/* SPORFSX - Iterative refinement for real symmetric PD system. One refinement step. */
static int sporfsx_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int sporfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'Y' || equed == 'y';
}

LAPACK_KERNEL FBR_EXPORT void sporfsx_(char *uplo, char *equed, int *n, int *nrhs, float *a, int *lda, float *af,
                                       int *ldaf, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond,
                                       float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp,
                                       int *n_params, float *params, float *work, int *iwork, int *info) {
    int nv = *n;
    int nrhsv = *nrhs;
    int ldbv = *ldb;
    int ldxv = *ldx;
    int min_leading;

    if (!uplo || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!sporfsx_valid_uplo(*uplo)) {
        *info = -1;
        return;
    }
    if (!sporfsx_valid_equed(*equed)) {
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

    extern void ssymm_(char *, char *, int *, int *, float *, float *, int *,
                       float *, int *, float *, float *, int *);

    float *tmp = work;
    for (int j = 0; j < nrhsv; j++) {
        float *xj = x + ((size_t)j * (size_t)ldxv);
        float *bj = b + ((size_t)j * (size_t)ldbv);
        /* residual: tmp = A*xj */
        float alpha = 1.0F;
        float beta = 0.0F;
        int one = 1;
        ssymm_("L", uplo, &nv, &one, &alpha, a, lda, xj, &ldxv, &beta, tmp, &nv);
        /* tmp = bj - A*xj */
        for (int i = 0; i < nv; i++) {
            tmp[i] = bj[i] - tmp[i];
        }
        /* solve A*dx = tmp */
        spotrs_(uplo, &nv, &one, af, ldaf, tmp, &nv, info);
        if (*info != 0) {
            return;
        }
        float errj = 0.0F;
        for (int i = 0; i < nv; i++) {
            float e = fabsf(tmp[i]) / (fabsf(bj[i]) + 1e-30F + fabsf(xj[i]));
            if (e > errj) {
                errj = e;
            }
        }
        berr[j] = errj;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = errj;
            err_bnds_comp[j] = errj;
        }
        for (int i = 0; i < nv; i++) {
            xj[i] += tmp[i];
        }
    }
    *rcond = 1.0F;
    (void)equed;
    (void)s;
    (void)n_params;
    (void)params;
    (void)iwork;
}
