/**
 * @file zhprfs.c
 * @brief Reference implementation of ZHPRFS (complex double Hermitian packed iterative refinement)
 */
#include <blas_reference.h>

extern void zhptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                    int *info);

static double zhprfs_abs(double _Complex value) {
    const double real_part = __real__ value;
    const double imag_part = __imag__ value;

    return sqrt((real_part * real_part) + (imag_part * imag_part));
}

static int zhprfs_upper_index(int row, int col) {
    return (col * (col + 1) / 2) + row;
}

static int zhprfs_lower_index(int row, int col, int n) {
    return (col * ((2 * n) - col + 1) / 2) + (row - col);
}

static double _Complex zhprfs_get_entry(char uplo, const double _Complex *ap, int n, int row, int col) {
    if (uplo == 'L' || uplo == 'l') {
        return (row >= col) ? ap[zhprfs_lower_index(row, col, n)] : conj(ap[zhprfs_lower_index(col, row, n)]);
    }

    return (row <= col) ? ap[zhprfs_upper_index(row, col)] : conj(ap[zhprfs_upper_index(col, row)]);
}

LAPACK_KERNEL FBR_EXPORT void zhprfs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, double _Complex *afp, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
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
            ferr[rhs] = 0.0;
            berr[rhs] = 0.0;
        }
        return;
    }

    for (int rhs = 0; rhs < nrhss; rhs++) {
        double _Complex *b_rhs = b + ((long)rhs * ldb_val);
        double _Complex *x_rhs = x + ((long)rhs * ldx_val);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int correction_info = 0;

        for (int row = 0; row < nn; row++) {
            double _Complex ax = 0.0 + (0.0 * _Complex_I);
            double denom = zhprfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double _Complex matrix_entry = zhprfs_get_entry(uplo_val, ap, nn, row, col);

                ax += matrix_entry * x_rhs[col];
                denom += zhprfs_abs(matrix_entry) * zhprfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = zhprfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zhprfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        zhptrs_(&uplo_val, n, &one, afp, ipiv, work, n, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = zhprfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zhprfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = zhprfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

