#include <blas_reference.h>
#include <math.h>

/* SGERFSX - Iterative refinement for real general system. One refinement step.  */
LAPACK_KERNEL FBR_EXPORT void sgerfsx_(char *trans, char *equed, int *n, int *nrhs,
                                        float *a, int *lda, float *af, int *ldaf,
                                        int *ipiv, float *r, float *c,
                                        float *b, int *ldb, float *x, int *ldx,
                                        float *rcond, float *berr,
                                        int *n_err_bnds, float *err_bnds_norm,
                                        int *n_params, float *params,
                                        float *work, int *iwork, int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;
    *info = 0;

    if (nv == 0 || nrhsv == 0) { *rcond = 1.0F; return; }

    extern void sgetrs_(char *, int *, int *, float *, int *, int *, float *, int *, int *);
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
        sgemm_("N", "N", &nv, &one, &nv, &alpha, a, lda, xj, &nv, &beta, tmp, &nv);
        /* solve A*dx = r */
        sgetrs_(trans, &nv, &one, af, ldaf, ipiv, tmp, &nv, info);
        if (*info != 0) return;
        /* backward error */
        float errj = 0.0F;
        for (int i = 0; i < nv; i++) {
            float e = fabsf(tmp[i]) / (fabsf(bj[i]) + 1e-30F + fabsf(xj[i]));
            if (e > errj) errj = e;
        }
        berr[j] = errj;
        for (int i = 0; i < nv; i++) xj[i] += tmp[i];
    }
    *rcond = 1.0F;
    (void)equed; (void)r; (void)c; (void)ldbv; (void)n_err_bnds;
    (void)err_bnds_norm; (void)n_params; (void)params; (void)iwork;
}
