/* SPPCON: Condition of packed positive definite matrix from PPCHOL factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void sppcon_(const char *uplo, const int *n, const float *ap,
        const float *anorm, float *rcond, float *work, int *iwork, int *info) {
    if (!n || !anorm || !rcond || !info) {
        if (info) {
            *info = 0;
        }
        if (rcond) {
            *rcond = 0.0F;
        }
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = 0.0F;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0F) {
        *info = -4;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm == 0.0F || !ap) {
        return;
    }
    (void)work;
    (void)iwork;
    /* Estimate rcond: for a Cholesky-factored packed matrix AP,
     * use the minimum diagonal of the factor as a lower bound */
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    float ainv_norm = 0.0F;
    for (int i = 0; i < nn; i++) {
        int jj;
        if (is_upper) {
            jj = ((i * (i + 1)) / 2) + i;
        } else {
            jj = i + ((i * ((2 * nn) - i - 1)) / 2);
        }
        float aii = ap[jj];
        if (aii <= 0.0F) {
            return;
        }
        float inv_aii = 1.0F / aii;
        if (inv_aii > ainv_norm) {
            ainv_norm = inv_aii;
        }
    }
    if (ainv_norm > 0.0F) {
        *rcond = 1.0F / (*anorm * ainv_norm);
    }
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}

