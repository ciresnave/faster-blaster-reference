#include <blas_reference.h>
#include <math.h>

/* DSYRFSX - Iterative refinement for real symmetric (non-Hermitian) system. */
LAPACK_KERNEL FBR_EXPORT void dsyrfsx_(char *uplo, char *equed, int *n, int *nrhs,
                                        double *a, int *lda, double *af, int *ldaf,
                                        int *ipiv, double *s,
                                        double *b, int *ldb, double *x, int *ldx,
                                        double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm,
                                        int *n_params, double *params,
                                        double *work, int *iwork, int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;
    *info = 0;

    if (nv == 0 || nrhsv == 0) { *rcond = 1.0; return; }

    extern void dsytrs_(char *, int *, int *, double *, int *,
                        int *, double *, int *, int *);
    extern void dsymm_(char *, char *, int *, int *, double *, double *, int *,
                       double *, int *, double *, double *, int *);

    double *tmp = work;
    for (int j = 0; j < nrhsv; j++) {
        double *xj = x + (size_t)j * (size_t)ldxv;
        double *bj = b + (size_t)j * (size_t)ldbv;
        double alpha = 1.0, beta = 0.0;
        int one = 1;
        dsymm_(uplo, "L", &nv, &one, &alpha, a, lda, xj, &nv, &beta, tmp, &nv);
        for (int i = 0; i < nv; i++) tmp[i] = bj[i] - tmp[i];
        dsytrs_(uplo, &nv, &one, af, ldaf, ipiv, tmp, &nv, info);
        if (*info != 0) return;
        double errj = 0.0;
        for (int i = 0; i < nv; i++) {
            double e = fabs(tmp[i]) / (fabs(bj[i]) + 1e-300 + fabs(xj[i]));
            if (e > errj) errj = e;
        }
        berr[j] = errj;
        for (int i = 0; i < nv; i++) xj[i] += tmp[i];
    }
    *rcond = 1.0;
    (void)equed; (void)s; (void)ldbv; (void)a; (void)lda;
    (void)n_err_bnds; (void)err_bnds_norm; (void)n_params; (void)params; (void)iwork;
}
