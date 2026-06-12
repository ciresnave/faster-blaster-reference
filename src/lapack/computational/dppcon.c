/* DPPCON: Condition of packed positive definite matrix from PPCHOL factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void dppcon_(const char *uplo, const int *n, const double *ap,
        const double *anorm, double *rcond, double *work, int *iwork, int *info) {
    if (!n || !anorm || !rcond || !info) {
        if (info) {
            *info = 0;
        }
        if (rcond) {
            *rcond = 0.0;
        }
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = 0.0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0) {
        *info = -4;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0 || !ap) {
        return;
    }
    (void)work;
    (void)iwork;
    /* Estimate rcond: for a Cholesky-factored packed matrix AP,
     * use the minimum diagonal of the factor as a lower bound */
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    double ainv_norm = 0.0;
    for (int i = 0; i < nn; i++) {
        int jj;
        if (is_upper) {
            jj = ((i * (i + 1)) / 2) + i;
        } else {
            jj = i + ((i * ((2 * nn) - i - 1)) / 2);
        }
        double aii = ap[jj];
        if (aii <= 0.0) {
            return;
        }
        double inv_aii = 1.0 / aii;
        if (inv_aii > ainv_norm) {
            ainv_norm = inv_aii;
        }
    }
    if (ainv_norm > 0.0) {
        *rcond = 1.0 / (*anorm * ainv_norm);
    }
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}

