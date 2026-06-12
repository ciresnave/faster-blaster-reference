/* sgesex - Extra-precision expert refinement via SGESVXX on pre-factored input */
#include <blas_reference.h>
#include <stdlib.h>

extern void sgesvxx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                     int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx,
                     float *rcond, float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm,
                     float *err_bnds_comp, int *nparams, float *params, float *work, int *iwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sgesex_(char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                                      int *ipiv, float *b, int *ldb, float *x, int *ldx, float *berr,
                                      int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                                      float *params, float *work, int *iwork, int *info) {
    int n_val;
    int nrhs_val;
    float *r = NULL;
    float *c = NULL;
    char fact = 'F';
    char equed = 'N';
    float rcond = 0.0F;
    float rpvgrw = 0.0F;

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
        if (af[i + (i * (*ldaf))] == 0.0F) {
            *info = i + 1;
            return;
        }
    }

    r = (float *)malloc((size_t)n_val * sizeof(*r));
    c = (float *)malloc((size_t)n_val * sizeof(*c));
    if (!r || !c) {
        free(r);
        free(c);
        *info = -1001;
        return;
    }

    for (int i = 0; i < n_val; ++i) {
        r[i] = 1.0F;
        c[i] = 1.0F;
    }

    sgesvxx_(&fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, &equed, r, c, b, ldb, x, ldx, &rcond, &rpvgrw, berr,
             n_err_bnds, err_bnds_norm, err_bnds_comp, nparams, params, work, iwork, info);

    free(r);
    free(c);
}
