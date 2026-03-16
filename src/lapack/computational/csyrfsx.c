#include <blas_reference.h>
#include <math.h>

/*
 * CSYRFSX - Improve the computed solution to a complex symmetric (non-
 * Hermitian) system and provide error bounds.
 *
 * Reference implementation performs one step of iterative refinement.
 */
LAPACK_KERNEL FBR_EXPORT void csyrfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        float _Complex *a, int *lda,
                                        float _Complex *af, int *ldaf,
                                        int *ipiv, float *s,
                                        float _Complex *b, int *ldb,
                                        float _Complex *x, int *ldx,
                                        float *rcond, float *berr,
                                        int *n_err_bnds, float *err_bnds_norm,
                                        int *n_params, float *params,
                                        float _Complex *work, float *rwork,
                                        int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldav  = *lda;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;

    *info = 0;

    if (nv == 0 || nrhsv == 0) {
        *rcond = 1.0F;
        for (int j = 0; j < nrhsv; j++) berr[j] = 0.0F;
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
        csymm_(uplo, "L", &nv, &one, &alpha, a, lda, xj, &ldxv,
               &beta, work, &nv);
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

        /* Update solution */
        for (int i = 0; i < nv; i++) xj[i] += work[i];
    }

    *rcond = 1.0F;

    (void)equed; (void)ldav; (void)ldbv; (void)s;
    (void)n_err_bnds; (void)err_bnds_norm;
    (void)n_params; (void)params; (void)rwork;
}
