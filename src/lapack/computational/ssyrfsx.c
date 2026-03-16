#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void ssymm_(char *, char *, int *, int *, float *, float *, int *,
                   float *, int *, float *, float *, int *);
extern void ssytrs_(char *, int *, int *, float *, int *,
                    int *, float *, int *, int *);

/* SSYRFSX - Iterative refinement for float symmetric indefinite (one step). */
LAPACK_KERNEL FBR_EXPORT void ssyrfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        float *a, int *lda, float *af, int *ldaf,
                                        int *ipiv, float *s, float *b, int *ldb,
                                        float *x, int *ldx, float *rcond,
                                        float *berr, int *n_err_bnds, float *err_bnds_norm,
                                        float *err_bnds_comp, int *nparams, float *params,
                                        float *work, int *iwork, int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldav  = *lda;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;
    *info = 0;
    (void)equed; (void)s; (void)rcond; (void)n_err_bnds;
    (void)err_bnds_norm; (void)err_bnds_comp; (void)nparams; (void)params; (void)iwork;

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
        ssymm_(uplo, "L", &nv_, &one_, &alpha, a, &ldav, xj, &nv_, &beta, r, &nv_);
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
        (void)ldxv;
    }
    free(r);
    (void)work;
}
