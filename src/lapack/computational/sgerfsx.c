#include <blas_reference.h>
#include <math.h>

/* SGERFSX - Iterative refinement for real general system. One refinement step.  */
static int sgerfsx_valid_trans(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static int sgerfsx_valid_equed(char equed) {
    return equed == 'N' || equed == 'n' || equed == 'R' || equed == 'r' || equed == 'C' || equed == 'c' ||
           equed == 'B' || equed == 'b';
}

LAPACK_KERNEL FBR_EXPORT void sgerfsx_(char *trans, char *equed, int *n, int *nrhs,
                                        float *a, int *lda, float *af, int *ldaf,
                                        int *ipiv, float *r, float *c,
                                        float *b, int *ldb, float *x, int *ldx,
                                        float *rcond, float *berr,
                                        int *n_err_bnds, float *err_bnds_norm,
                                        float *err_bnds_comp, int *n_params, float *params,
                                        float *work, int *iwork, int *info) {
    int min_leading;
    const int nv = *n;
    const int nrhsv = *nrhs;
    const int ldbv = *ldb;
    const int ldxv = *ldx;

    if (!trans || !equed || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !rcond || !berr || !info) {
        return;
    }

    *info = 0;

    min_leading = (nv > 0) ? nv : 1;
    if (!sgerfsx_valid_trans(*trans)) {
        *info = -1;
        return;
    }
    if (!sgerfsx_valid_equed(*equed)) {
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

    *rcond = 1.0F;

    extern void sgemm_(char *, char *, int *, int *, int *, float *, float *, int *,
                       float *, int *, float *, float *, int *);

    float *tmp = work;
    for (int j = 0; j < nrhsv; j++) {
        float *xj = x + (size_t)j * (size_t)ldxv;
        float *bj = b + (size_t)j * (size_t)ldbv;
        /* residual = bj - A*xj */
        for (int i = 0; i < nv; i++) tmp[i] = bj[i];
        float alpha = -1.0F, beta = 1.0F;
        int one = 1;
        int gemm_n = nv;
        int gemm_ldb = ldxv;
        int gemm_ldc = nv;
        sgemm_("N", "N", &gemm_n, &one, &gemm_n, &alpha, a, lda, xj, &gemm_ldb, &beta, tmp, &gemm_ldc);
        /* solve A*dx = r */
        int solve_n = nv;
        int solve_ldb = nv;
        sgetrs_(trans, &solve_n, &one, af, ldaf, ipiv, tmp, &solve_ldb, info);
        if (*info != 0) return;
        /* backward error */
        float errj = 0.0F;
        for (int i = 0; i < nv; i++) {
            float e = fabsf(tmp[i]) / (fabsf(bj[i]) + 1e-30F + fabsf(xj[i]));
            if (e > errj) errj = e;
        }
        berr[j] = errj;
        if (n_err_bnds && *n_err_bnds > 0 && err_bnds_norm && err_bnds_comp) {
            err_bnds_norm[j] = errj;
            err_bnds_comp[j] = errj;
        }
        for (int i = 0; i < nv; i++) xj[i] += tmp[i];
    }

    (void)equed; (void)r; (void)c; (void)ldbv;
    (void)n_params; (void)params; (void)iwork;
}
