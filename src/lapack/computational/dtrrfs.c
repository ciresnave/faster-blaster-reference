/**
 * @file dtrrfs.c
 * @brief Reference implementation of DTRRFS (real double triangular iterative refinement)
 */
#include <blas_reference.h>

extern void dtrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                    const double *a, int *lda, double *b, int *ldb, int *info);

static double dtrrfs_matrix_entry(char uplo, char diag, const double *a, int lda, int row, int col) {
    if (row == col && (diag == 'U' || diag == 'u')) {
        return 1.0;
    }
    if (uplo == 'U' || uplo == 'u') {
        return (row <= col) ? a[row + (col * lda)] : 0.0;
    }
    return (row >= col) ? a[row + (col * lda)] : 0.0;
}

static double dtrrfs_op_entry(char uplo, char trans, char diag, const double *a, int lda, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return dtrrfs_matrix_entry(uplo, diag, a, lda, row, col);
    }
    return dtrrfs_matrix_entry(uplo, diag, a, lda, col, row);
}

LAPACK_KERNEL FBR_EXPORT void dtrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                                      const double *a, int *lda, const double *b, int *ldb, const double *x, int *ldx,
                                      double *ferr, double *berr, double *work, int *iwork, int *info) {
    int nn = *n;
    int nrhss = *nrhs;
    int lda_v = *lda;
    int ldb_v = *ldb;
    int ldx_v = *ldx;
    int min_ld = (nn > 1) ? nn : 1;

    int one = 1;
    const char uplo_v = *uplo;
    const char trans_v = *trans;
    const char diag_v = *diag;

    (void)iwork;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!trans ||
        (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't' && *trans != 'C' && *trans != 'c')) {
        *info = -2;
        return;
    }
    if (!diag || (*diag != 'N' && *diag != 'n' && *diag != 'U' && *diag != 'u')) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nrhss < 0) {
        *info = -5;
        return;
    }
    if (lda_v < min_ld) {
        *info = -7;
        return;
    }
    if (ldb_v < min_ld) {
        *info = -9;
        return;
    }
    if (ldx_v < min_ld) {
        *info = -11;
        return;
    }

    if (nn == 0 || nrhss == 0) {
        for (int j = 0; j < nrhss; ++j) {
            ferr[j] = 0.0;
            berr[j] = 0.0;
        }
        return;
    }

    for (int j = 0; j < nrhss; ++j) {
        const double *b_rhs = b + ((ptrdiff_t)j * ldb_v);
        double *x_rhs = (double *)x + ((ptrdiff_t)j * ldx_v);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int correction_info = 0;

        ferr[j] = 0.0;
        berr[j] = 0.0;

        for (int row = 0; row < nn; ++row) {
            double ax = 0.0;
            double denom = fabs(b_rhs[row]);

            for (int col = 0; col < nn; ++col) {
                const double entry = dtrrfs_op_entry(uplo_v, trans_v, diag_v, a, lda_v, row, col);

                ax += entry * x_rhs[col];
                denom += fabs(entry) * fabs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = fabs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (fabs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        dtrtrs_(uplo, trans, diag, &nn, &one, a, lda, work, &nn, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; ++row) {
            const double correction_abs = fabs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (fabs(x_rhs[row]) > solution_norm) {
                solution_norm = fabs(x_rhs[row]);
            }
        }

        ferr[j] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[j] = berr_val;
    }
}
