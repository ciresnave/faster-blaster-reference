#include <blas_reference.h>

extern void dsytrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
                    double *b, const int *ldb, int *info);

static double dsyrfs_abs(double value) {
    return fabs(value);
}

static double dsyrfs_get_entry(char uplo, const double *a, int lda, int row, int col) {
    if (uplo == 'L' || uplo == 'l') {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void dsyrfs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda,
                                      const double *af, const int *ldaf, const int *ipiv, const double *b,
                                      const int *ldb, double *x, const int *ldx, double *ferr, double *berr,
                                      double *work, int *iwork, int *info) {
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
    const int one = 1;
    const char uplo_val = *uplo;

    (void)iwork;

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
        const double *b_rhs = b + b_offset;
        double *x_rhs = x + x_offset;
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int correction_info = 0;

        for (int row = 0; row < nn; row++) {
            double ax = 0.0;
            double denom = dsyrfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; col++) {
                const double matrix_entry = dsyrfs_get_entry(uplo_val, a, lda_val, row, col);

                ax += matrix_entry * x_rhs[col];
                denom += dsyrfs_abs(matrix_entry) * dsyrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = dsyrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (dsyrfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        dsytrs_(&uplo_val, n, &one, af, ldaf, ipiv, work, n, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; row++) {
            const double correction_abs = dsyrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (dsyrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = dsyrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}
