/**
 * @file zsyrfs.c
 * @brief Reference implementation of ZSYRFS (complex double symmetric iterative refinement)
 */
#include <blas_reference.h>

extern void zsytrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                    int *ldb, int *info);

static double zsyrfs_abs(double _Complex value) {
    const double real_part = __real__ value;
    const double imag_part = __imag__ value;
    return sqrt((real_part * real_part) + (imag_part * imag_part));
}

static double _Complex zsyrfs_get_entry(char uplo, const double _Complex *a, int lda, int row, int col) {
    if (uplo == 'L' || uplo == 'l') {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void zsyrfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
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
            ferr[rhs] = 0.0;
            berr[rhs] = 0.0;
        }
        return;
    }

    for (int rhs = 0; rhs < nrhss; rhs++) {
        const ptrdiff_t b_offset = ((ptrdiff_t)rhs * (ptrdiff_t)ldb_val);
        const ptrdiff_t x_offset = ((ptrdiff_t)rhs * (ptrdiff_t)ldx_val);
        double _Complex *b_rhs = b + b_offset;
        double _Complex *x_rhs = x + x_offset;
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int correction_info = 0;

        for (int row = 0; row < nn; row++) {
            double _Complex ax = 0.0 + (0.0 * _Complex_I);
            double denom = zsyrfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double _Complex matrix_entry = zsyrfs_get_entry(uplo_val, a, lda_val, row, col);

                ax += matrix_entry * x_rhs[col];
                denom += zsyrfs_abs(matrix_entry) * zsyrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = zsyrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zsyrfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        zsytrs_(&uplo_val, n, &one, af, ldaf, ipiv, work, n, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = zsyrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zsyrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = zsyrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

