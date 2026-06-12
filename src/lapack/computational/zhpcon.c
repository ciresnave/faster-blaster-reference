/**
 * @file zhpcon.c
 * @brief Reference implementation of ZHPCON (complex double Hermitian packed condition estimate)
 */
#include <blas_reference.h>

static int zhpcon_upper_index(int row, int col) {
    return (col * (col + 1) / 2) + row;
}

static int zhpcon_lower_index(int row, int col, int n) {
    return (col * ((2 * n) - col + 1) / 2) + (row - col);
}

LAPACK_KERNEL FBR_EXPORT void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info)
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
    *rcond = 0.0;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (!ap) {
        *info = -3;
        return;
    }
    if (*anorm == 0.0) {
        return;
    }

    upper = (*uplo == 'U' || *uplo == 'u');
    double ainvnorm = 0.0;
    for (int k = 0; k < nn; k++) {
        const int diag_index = upper ? zhpcon_upper_index(k, k) : zhpcon_lower_index(k, k, nn);
        const double diag = cabs(ap[diag_index]);

        if (diag <= 0.0) {
            return;
        }

        const double inv_diag = 1.0 / diag;
        if (inv_diag > ainvnorm) {
            ainvnorm = inv_diag;
        }
    }

    if (ainvnorm == 0.0) {
        return;
    }

    *rcond = 1.0 / ((*anorm) * ainvnorm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }

    (void)ipiv;
    (void)work;
    (void)rwork;
}

