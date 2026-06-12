/**
 * @file csyrfs.c
 * @brief Reference implementation of CSYRFS (complex float symmetric iterative refinement)
 */
#include <blas_reference.h>

extern void csytrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
                    int *info);

static float csyrfs_abs(float _Complex value) {
    const float real_part = __real__ value;
    const float imag_part = __imag__ value;
    return sqrtf((real_part * real_part) + (imag_part * imag_part));
}

static float _Complex csyrfs_get_entry(char uplo, const float _Complex *a, int lda, int row, int col) {
    if (uplo == 'L' || uplo == 'l') {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void csyrfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    const int nn = *n;
    const int nrhss = *nrhs;
    const int lda_val = *lda;
    const int ldaf_val = *ldaf;
    const int ldb_val = *ldb;
    const int ldx_val = *ldx;
    int one = 1;
    char uplo_val = *uplo;

    (void)rwork;

    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nrhss < 0) {
        *info = -3;
        return;
    }
    if (lda_val < 1 || (nn > 0 && lda_val < nn)) {
        *info = -5;
        return;
    }
    if (ldaf_val < 1 || (nn > 0 && ldaf_val < nn)) {
        *info = -7;
        return;
    }
    if (ldb_val < 1 || (nn > 0 && ldb_val < nn)) {
        *info = -10;
        return;
    }
    if (ldx_val < 1 || (nn > 0 && ldx_val < nn)) {
        *info = -12;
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
        const ptrdiff_t b_offset = ((ptrdiff_t)rhs * (ptrdiff_t)ldb_val);
        const ptrdiff_t x_offset = ((ptrdiff_t)rhs * (ptrdiff_t)ldx_val);
        float _Complex *b_rhs = b + b_offset;
        float _Complex *x_rhs = x + x_offset;
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;
        int correction_info = 0;

        for (int row = 0; row < nn; row++) {
            float _Complex ax = 0.0F + (0.0F * _Complex_I);
            float denom = csyrfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const float _Complex matrix_entry = csyrfs_get_entry(uplo_val, a, lda_val, row, col);

                ax += matrix_entry * x_rhs[col];
                denom += csyrfs_abs(matrix_entry) * csyrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0F) {
                const float ratio = csyrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (csyrfs_abs(work[row]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        csytrs_(&uplo_val, n, &one, af, ldaf, ipiv, work, n, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const float correction_abs = csyrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (csyrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = csyrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

