#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void zgemv_(char *, int *, int *, double _Complex *, double _Complex *,
                   int *, double _Complex *, int *, double _Complex *,
                   double _Complex *, int *);
extern void zgetrs_(char *, int *, int *, double _Complex *, int *,
                    int *, double _Complex *, int *, int *);

/* ZGERFSX - Iterative refinement for double complex general (one step). */
LAPACK_KERNEL FBR_EXPORT void zgerfsx_(char *trans, char *equed, int *n, int *nrhs,
                                        double _Complex *a, int *lda,
                                        double _Complex *af, int *ldaf, int *ipiv,
                                        double *r, double *c,
                                        double _Complex *b, int *ldb,
                                        double _Complex *x, int *ldx,
                                        double *rcond, double *berr,
                                        int *n_err_bnds, double *err_bnds_norm,
                                        double *err_bnds_comp, int *nparams,
                                        double *params, double _Complex *work,
                                        double *rwork, int *info) {
    const int nv    = *n;
    const int nrhsv = *nrhs;
    const int ldav  = *lda;
    const int ldafv = *ldaf;
    const int ldbv  = *ldb;
    const int ldxv  = *ldx;
    *info = 0;
    (void)equed; (void)r; (void)c; (void)rcond; (void)n_err_bnds;
    (void)err_bnds_norm; (void)err_bnds_comp; (void)nparams; (void)params; (void)rwork;

    double _Complex *res = (double _Complex*)malloc((size_t)nv * sizeof(double _Complex));
    if (!res) { *info = -1; return; }

    char notrans[2] = "N";
    double _Complex one_c  = 1.0 + 0.0 * _Complex_I;
    double _Complex neg1_c = -1.0 + 0.0 * _Complex_I;

    for (int j = 0; j < nrhsv; j++) {
        double _Complex *bj  = b  + (size_t)j * (size_t)ldbv;
        double _Complex *xj  = x  + (size_t)j * (size_t)ldxv;

        /* res = b - A*x */
        for (int i = 0; i < nv; i++) res[i] = bj[i];

        double _Complex m1 = -1.0 + 0.0 * _Complex_I, p1 = 1.0 + 0.0 * _Complex_I;
        int one_i = 1;
        int nv_   = nv;
        zgemv_(trans, &nv_, &nv_, &m1, a, &ldav, xj, &one_i, &p1, res, &one_i);

        /* solve A*dx = res */
        int nrhs1 = 1;
        zgetrs_(notrans, &nv_, &nrhs1, af, &ldafv, ipiv, res, &nv_, info);
        if (*info != 0) break;
        for (int i = 0; i < nv; i++) xj[i] += res[i];

        /* backward error */
        double rnorm = 0.0, xbnorm = 0.0;
        for (int i = 0; i < nv; i++) {
            double rv = cabs(res[i]);
            double bv = cabs(bj[i]) + cabs(xj[i]);
            if (rv > rnorm) rnorm = rv;
            if (bv > xbnorm) xbnorm = bv;
        }
        berr[j] = (xbnorm > 0.0) ? rnorm / xbnorm : 0.0;
        (void)one_c; (void)neg1_c;
    }
    free(res);
    (void)work;
}
