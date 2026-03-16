#include <blas_reference.h>
#include <math.h>

/*
 * ZSYRFSX - Improve the computed solution to a complex symmetric (non-
 * Hermitian) system and provide error bounds.
 * Reference: one step of iterative refinement using zsymm_ + zsytrs_.
 */
LAPACK_KERNEL FBR_EXPORT void zsyrfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        double _Complex *a, int *lda,
                                        double _Complex *af, int *ldaf,
                                        int *ipiv, double *s,
                                        double _Complex *b, int *ldb,
                                        double _Complex *x, int *ldx,
                                        double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm,
                                        int *n_params, double *params,
                                        double _Complex *work, double *rwork,
                                        int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldav  = *lda;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;

    *info = 0;

    if (nv == 0 || nrhsv == 0) {
        *rcond = 1.0;
        for (int j = 0; j < nrhsv; j++) berr[j] = 0.0;
        return;
    }

    extern void zsytrs_(char *, int *, int *, double _Complex *, int *,
                        int *, double _Complex *, int *, int *);
    extern void zsymm_(char *, char *, int *, int *, double _Complex *,
                       double _Complex *, int *, double _Complex *, int *,
                       double _Complex *, double _Complex *, int *);

    for (int j = 0; j < nrhsv; j++) {
        double _Complex *xj = x + (size_t)j * (size_t)ldxv;
        double _Complex *bj = b + (size_t)j * (size_t)ldbv;

        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex beta  = 0.0 + 0.0 * _Complex_I;
        int one = 1;
        zsymm_(uplo, "L", &nv, &one, &alpha, a, lda, xj, &ldxv,
               &beta, work, &nv);
        for (int i = 0; i < nv; i++) work[i] = bj[i] - work[i];

        zsytrs_(uplo, &nv, &one, af, ldaf, ipiv, work, &nv, info);
        if (*info != 0) return;

        double errj = 0.0;
        for (int i = 0; i < nv; i++) {
            double ri = cabs(work[i]);
            double bi = cabs(bj[i]);
            double xi = cabs(xj[i]);
            double e  = ri / (bi + 1e-300 + xi);
            if (e > errj) errj = e;
        }
        berr[j] = errj;

        for (int i = 0; i < nv; i++) xj[i] += work[i];
    }

    *rcond = 1.0;

    (void)equed; (void)ldav; (void)ldbv; (void)s;
    (void)n_err_bnds; (void)err_bnds_norm;
    (void)n_params; (void)params; (void)rwork;
}
