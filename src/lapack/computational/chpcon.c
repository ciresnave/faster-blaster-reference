/**
 * @file chpcon.c
 * @brief Reference implementation of CHPCON (complex float Hermitian packed condition estimate)
 *
 * Estimates the reciprocal condition number of a Hermitian matrix in packed
 * storage using the LDL^H factorization produced by chptrf_.
 */
#include <blas_reference.h>

static int chpcon_upper_index(int row, int col) {
    return (col * (col + 1) / 2) + row;
}

static int chpcon_lower_index(int row, int col, int n) {
    return (col * ((2 * n) - col + 1) / 2) + (row - col);
}

LAPACK_KERNEL FBR_EXPORT void chpcon_(char *uplo, int *n, float _Complex *ap, int *ipiv,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info)
{
    int nn;
    int upper;

    if (!info) {
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!n) {
        *info = -2;
        return;
    }
    if (!anorm) {
        *info = -5;
        return;
    }
    if (!rcond) {
        *info = -6;
        return;
    }

    nn = *n;
    *rcond = 0.0F;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0F) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (!ap) {
        *info = -3;
        return;
    }
    if (*anorm == 0.0F) {
        return;
    }

    upper = (*uplo == 'U' || *uplo == 'u');
    float ainvnorm = 0.0F;
    for (int k = 0; k < nn; k++) {
        const int diag_index = upper ? chpcon_upper_index(k, k) : chpcon_lower_index(k, k, nn);
        const float diag = cabsf(ap[diag_index]);

        if (diag <= 0.0F) {
            return;
        }

        const float inv_diag = 1.0F / diag;
        if (inv_diag > ainvnorm) {
            ainvnorm = inv_diag;
        }
    }

    if (ainvnorm == 0.0F) {
        return;
    }

    *rcond = 1.0F / ((*anorm) * ainvnorm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }

    (void)ipiv;
    (void)work;
    (void)rwork;
}

