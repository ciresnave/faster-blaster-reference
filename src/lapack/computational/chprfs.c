/**
 * @file chprfs.c
 * @brief Reference implementation of CHPRFS (complex float Hermitian packed iterative refinement)
 */
#include <blas_reference.h>

extern void chptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                    int *info);

static float chprfs_abs(float _Complex value) {
    const float real_part = __real__ value;
    const float imag_part = __imag__ value;

    return sqrtf((real_part * real_part) + (imag_part * imag_part));
}

static int chprfs_upper_index(int row, int col) {
    return (col * (col + 1) / 2) + row;
}

static int chprfs_lower_index(int row, int col, int n) {
    return (col * ((2 * n) - col + 1) / 2) + (row - col);
}

static float _Complex chprfs_get_entry(char uplo, const float _Complex *ap, int n, int row, int col) {
    if (uplo == 'L' || uplo == 'l') {
        return (row >= col) ? ap[chprfs_lower_index(row, col, n)] : conjf(ap[chprfs_lower_index(col, row, n)]);
    }

    return (row <= col) ? ap[chprfs_upper_index(row, col)] : conjf(ap[chprfs_upper_index(col, row)]);
}

LAPACK_KERNEL FBR_EXPORT void chprfs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    int nn;
    int nrhss;
    int ldb_val;
    int ldx_val;
    int one = 1;
    char uplo_val;

    (void)rwork;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    nn = *n;
    nrhss = *nrhs;
    ldb_val = *ldb;
    ldx_val = *ldx;
    uplo_val = *uplo;

    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nrhss < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < 1 || (nn > 0 && ldb_val < nn)) {
        *info = -8;
        return;
    }
    if (ldx_val < 1 || (nn > 0 && ldx_val < nn)) {
        *info = -10;
        return;
    }

    if (nn == 0 || nrhss == 0) {
        for (int rhs = 0; rhs < nrhss; rhs++) {
            ferr[rhs] = 0.0F;
            berr[rhs] = 0.0F;
        }
        return;
    }

    for (int rhs = 0; rhs < nrhss; rhs++) {
        float _Complex *b_rhs = b + ((long)rhs * ldb_val);
        float _Complex *x_rhs = x + ((long)rhs * ldx_val);
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;
        int correction_info = 0;

        for (int row = 0; row < nn; row++) {
            float _Complex ax = 0.0F + (0.0F * _Complex_I);
            float denom = chprfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const float _Complex matrix_entry = chprfs_get_entry(uplo_val, ap, nn, row, col);

                ax += matrix_entry * x_rhs[col];
                denom += chprfs_abs(matrix_entry) * chprfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0F) {
                const float ratio = chprfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (chprfs_abs(work[row]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        chptrs_(&uplo_val, n, &one, afp, ipiv, work, n, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = chprfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (chprfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = chprfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

