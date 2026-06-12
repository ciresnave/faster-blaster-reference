/**
 * @file ctrrfs.c
 * @brief Reference implementation of CTRRFS (complex float triangular iterative refinement)
 */
#include <blas_reference.h>

extern void ctrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                    const float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);

static float ctrrfs_abs(float _Complex value) {
    return sqrtf((__real__(value) * __real__(value)) + (__imag__(value) * __imag__(value)));
}

static float _Complex ctrrfs_matrix_entry(char uplo, char diag, const float _Complex *a, int lda, int row, int col) {
    if (row == col && (diag == 'U' || diag == 'u')) {
        return 1.0F;
    }
    if (uplo == 'U' || uplo == 'u') {
        return (row <= col) ? a[row + (col * lda)] : 0.0F;
    }
    return (row >= col) ? a[row + (col * lda)] : 0.0F;
}

static float _Complex ctrrfs_op_entry(char uplo, char trans, char diag, const float _Complex *a, int lda, int row,
                                      int col) {
    if (trans == 'N' || trans == 'n') {
        return ctrrfs_matrix_entry(uplo, diag, a, lda, row, col);
    }

    {
        float _Complex entry = ctrrfs_matrix_entry(uplo, diag, a, lda, col, row);

        if (trans == 'C' || trans == 'c') {
            return conjf(entry);
        }
        return entry;
    }
}

LAPACK_KERNEL FBR_EXPORT void ctrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                                      const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                                      const float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
                                      float *rwork, int *info) {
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
            ferr[j] = 0.0F;
            berr[j] = 0.0F;
        }
        return;
    }

    for (int j = 0; j < nrhss; ++j) {
        const float _Complex *b_rhs = b + ((ptrdiff_t)j * ldb_v);
        float _Complex *x_rhs = (float _Complex *)x + ((ptrdiff_t)j * ldx_v);
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;
        int correction_info = 0;

        ferr[j] = 0.0F;
        berr[j] = 0.0F;

        for (int row = 0; row < nn; ++row) {
            float _Complex ax = 0.0F;
            float denom = ctrrfs_abs(b_rhs[row]);

            for (int col = 0; col < nn; ++col) {
                const float _Complex entry = ctrrfs_op_entry(uplo_v, trans_v, diag_v, a, lda_v, row, col);

                ax += entry * x_rhs[col];
                denom += ctrrfs_abs(entry) * ctrrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0F) {
                const float ratio = ctrrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (ctrrfs_abs(work[row]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        ctrtrs_(uplo, trans, diag, &nn, &one, a, lda, work, &nn, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int row = 0; row < nn; ++row) {
            const float correction_abs = ctrrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (ctrrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = ctrrfs_abs(x_rhs[row]);
            }
        }

        ferr[j] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[j] = berr_val;
    }
}
