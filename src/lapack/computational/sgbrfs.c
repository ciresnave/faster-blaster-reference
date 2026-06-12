/* sgbrfs */
#include <blas_reference.h>

extern void sgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float *ab,
                    const int *ldab, const int *ipiv, float *b, const int *ldb, int *info);

static float sgbrfs_matrix_entry(const float *ab, int ldab, int kl, int ku, int row, int col) {
    if (row < 0 || col < 0) {
        return 0.0F;
    }
    if (row < col - ku || row > col + kl) {
        return 0.0F;
    }
    return ab[(ku + row - col) + (col * ldab)];
}

static float sgbrfs_op_entry(char trans, const float *ab, int ldab, int kl, int ku, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return sgbrfs_matrix_entry(ab, ldab, kl, ku, row, col);
    }
    return sgbrfs_matrix_entry(ab, ldab, kl, ku, col, row);
}

LAPACK_KERNEL FBR_EXPORT void sgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab,
                                      float *afb, int *ldafb, int *ipiv, float *b, int *ldb, float *x, int *ldx,
                                      float *ferr, float *berr, float *work, int *iwork, int *info) {
    int n_val = *n;
    int kl_val = *kl;
    int ku_val = *ku;
    int nrhs_val = *nrhs;
    int ldab_val = *ldab;
    int ldafb_val = *ldafb;
    int ldb_val = *ldb;
    int ldx_val = *ldx;
    int min_ldab;
    int min_ldafb;
    int min_ldb = (n_val > 1) ? n_val : 1;
    int one = 1;
    const char trans_v = *trans;

    (void)iwork;

    *info = 0;
    if (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't' && *trans != 'C' && *trans != 'c') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (kl_val < 0) {
        *info = -3;
        return;
    }
    if (ku_val < 0) {
        *info = -4;
        return;
    }
    if (nrhs_val < 0) {
        *info = -5;
        return;
    }
    min_ldab = kl_val + ku_val + 1;
    min_ldafb = (2 * kl_val) + ku_val + 1;
    if (ldab_val < min_ldab) {
        *info = -7;
        return;
    }
    if (ldafb_val < min_ldafb) {
        *info = -9;
        return;
    }
    if (ldb_val < min_ldb) {
        *info = -12;
        return;
    }
    if (ldx_val < min_ldb) {
        *info = -14;
        return;
    }

    if (n_val == 0 || nrhs_val == 0) {
        for (int rhs = 0; rhs < nrhs_val; ++rhs) {
            ferr[rhs] = 0.0F;
            berr[rhs] = 0.0F;
        }
        return;
    }

    for (int rhs = 0; rhs < nrhs_val; ++rhs) {
        float *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        float *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;
        int solve_info = 0;

        ferr[rhs] = 0.0F;
        berr[rhs] = 0.0F;

        for (int row = 0; row < n_val; ++row) {
            float ax = 0.0F;
            float denom = fabsf(b_rhs[row]);

            for (int col = 0; col < n_val; ++col) {
                const float entry = sgbrfs_op_entry(trans_v, ab, ldab_val, kl_val, ku_val, row, col);

                ax += entry * x_rhs[col];
                denom += fabsf(entry) * fabsf(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0F) {
                const float ratio = fabsf(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (fabsf(work[row]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        sgbtrs_(trans, n, kl, ku, &one, afb, ldafb, ipiv, work, &n_val, &solve_info);
        if (solve_info != 0) {
            *info = solve_info;
            return;
        }

        for (int row = 0; row < n_val; ++row) {
            const float correction_abs = fabsf(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (fabsf(x_rhs[row]) > solution_norm) {
                solution_norm = fabsf(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}
