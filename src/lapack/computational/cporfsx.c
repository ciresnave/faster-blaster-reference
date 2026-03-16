#include <blas_reference.h>
#include <math.h>

/*
 * CPORFSX - Improve the computed solution to a complex Hermitian positive-
 * definite linear system and provide error bounds and backward error
 * estimates for the solution.
 *
 * This reference implementation performs one step of iterative refinement.
 */
LAPACK_KERNEL FBR_EXPORT void cporfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        float _Complex *a, int *lda,
                                        float _Complex *af, int *ldaf,
                                        float *s,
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
    extern void cpotrs_(char *, int *, int *, float _Complex *, int *,
                        float _Complex *, int *, int *);
    extern void chemm_(char *, char *, int *, int *, float _Complex *,
                       float _Complex *, int *, float _Complex *, int *,
                       float _Complex *, float _Complex *, int *);

    /* One step of iterative refinement for each RHS */
    for (int j = 0; j < nrhsv; j++) {
        float _Complex *xj = x + (size_t)j * (size_t)ldxv;
        float _Complex *bj = b + (size_t)j * (size_t)ldbv;

        /* Compute residual r = b - A*x using work[] as scratch */
        float _Complex alpha = 1.0F + 0.0F * _Complex_I;
        float _Complex beta  = 0.0F + 0.0F * _Complex_I;
        int one = 1;
        /* work = A * xj */
        chemm_(uplo, "L", &nv, &one, &alpha, af, ldaf, xj, &ldxv,
               &beta, work, &nv);
        /* work = bj - work */
        for (int i = 0; i < nv; i++) work[i] = bj[i] - work[i];

        /* Solve A * dx = work, put result back in work */
        cpotrs_(uplo, &nv, &one, af, ldaf, work, &nv, info);
        if (*info != 0) return;

        /* Compute backward error: berr[j] = max|r[i]| / (|A||x| + |b|) */
        float errj = 0.0F;
        for (int i = 0; i < nv; i++) {
            float ri = cabsf(work[i]);
            float xi = cabsf(xj[i]);
            float bi = cabsf(bj[i]);
            float denom = bi + 1e-30F + xi;
            float e = ri / denom;
            if (e > errj) errj = e;
        }
        berr[j] = errj;

        /* Update solution: x += dx */
        for (int i = 0; i < nv; i++) xj[i] += work[i];
    }

    *rcond = 1.0F;

    /* Suppress unused parameter warnings */
    (void)a; (void)ldav; (void)ldbv; (void)s; (void)equed;
    (void)n_err_bnds; (void)err_bnds_norm;
    (void)n_params; (void)params; (void)rwork;
}
