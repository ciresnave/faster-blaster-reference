/* dgesex - Extra-precision expert refinement via DGESVXX on pre-factored input */
#include <blas_reference.h>
#include <stdlib.h>

extern void dgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af,
                     int *ldaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x,
                     int *ldx, double *rcond, double *rpvgrw, double *berr, int *n_err_bnds,
                     double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params, double *work,
                     int *iwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dgesex_(char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                                      int *ipiv, double *b, int *ldb, double *x, int *ldx, double *berr,
                                      int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                                      double *params, double *work, int *iwork, int *info) {
    int n_val;
    int nrhs_val;
    double *r = NULL;
    double *c = NULL;
    char fact = 'F';
    char equed = 'N';
    double rcond = 0.0;
    double rpvgrw = 0.0;

    if (!trans || !n || !nrhs || !lda || !ldaf || !ldb || !ldx || !info) {
        return;
    }

    n_val = *n;
    nrhs_val = *nrhs;

    *info = 0;
    if (*trans != 'N' && *trans != 'T' && *trans != 'C') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (*lda < n_val) {
        *info = -5;
        return;
    }
    if (*ldaf < n_val) {
        *info = -7;
        return;
    }
    if (*ldb < n_val) {
        *info = -9;
        return;
    }
    if (*ldx < n_val) {
        *info = -11;
        return;
    }

    if (n_val == 0 || nrhs_val == 0) {
        return;
    }

    for (int i = 0; i < n_val; ++i) {
        if (af[i + (i * (*ldaf))] == 0.0) {
            *info = i + 1;
            return;
        }
    }

    r = (double *)malloc((size_t)n_val * sizeof(*r));
    c = (double *)malloc((size_t)n_val * sizeof(*c));
    if (!r || !c) {
        free(r);
        free(c);
        *info = -1001;
        return;
    }

    for (int i = 0; i < n_val; ++i) {
        r[i] = 1.0;
        c[i] = 1.0;
    }

    dgesvxx_(&fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, &equed, r, c, b, ldb, x, ldx, &rcond, &rpvgrw, berr,
             n_err_bnds, err_bnds_norm, err_bnds_comp, nparams, params, work, iwork, info);

    free(r);
    free(c);
}
