/**
 * @file ztrrfs.c
 * @brief Reference implementation of ZTRRFS (complex double triangular iterative refinement)
 */
#include <blas_reference.h>

extern void ztrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                    const double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

static double ztrrfs_abs(double _Complex value) {
    return sqrt((__real__(value) * __real__(value)) + (__imag__(value) * __imag__(value)));
}

static double _Complex ztrrfs_matrix_entry(char uplo, char diag, const double _Complex *a, int lda, int row,
                                           int col) {
    if (row == col && (diag == 'U' || diag == 'u')) {
        return 1.0;
    }
    if (uplo == 'U' || uplo == 'u') {
        return (row <= col) ? a[row + (col * lda)] : 0.0;
    }
    return (row >= col) ? a[row + (col * lda)] : 0.0;
}

static double _Complex ztrrfs_op_entry(char uplo, char trans, char diag, const double _Complex *a, int lda, int row,
                                       int col) {
    if (trans == 'N' || trans == 'n') {
        return ztrrfs_matrix_entry(uplo, diag, a, lda, row, col);
    }

    {
        double _Complex entry = ztrrfs_matrix_entry(uplo, diag, a, lda, col, row);

        if (trans == 'C' || trans == 'c') {
            return conj(entry);
        }
        return entry;
    }
}

LAPACK_KERNEL FBR_EXPORT void ztrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                                      const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                                      const double _Complex *x, int *ldx, double *ferr, double *berr,
                                      double _Complex *work, double *rwork, int *info) {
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

    (void)rwork;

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
        const double _Complex *b_rhs = b + ((ptrdiff_t)j * ldb_v);
        double _Complex *x_rhs = (double _Complex *)x + ((ptrdiff_t)j * ldx_v);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int correction_info = 0;

        ferr[j] = 0.0;
        berr[j] = 0.0;

        for (int row = 0; row < nn; ++row) {
            double _Complex ax = 0.0;
            double denom = ztrrfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; ++col) {
                const double _Complex entry = ztrrfs_op_entry(uplo_v, trans_v, diag_v, a, lda_v, row, col);

                ax += entry * x_rhs[col];
                denom += ztrrfs_abs(entry) * ztrrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = ztrrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (ztrrfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        ztrtrs_(uplo, trans, diag, &nn, &one, a, lda, work, &nn, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; ++row) {
            const double correction_abs = ztrrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (ztrrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = ztrrfs_abs(x_rhs[row]);
            }
        }

        ferr[j] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[j] = berr_val;
    }
}
