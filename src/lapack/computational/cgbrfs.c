/**
 * @file cgbrfs.c
 * @brief Reference implementation of CGBRFS (complex float banded general iterative refinement)
 */
#include <blas_reference.h>

extern void cgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs,
                    const float _Complex *ab, const int *ldab, const int *ipiv, float _Complex *b, const int *ldb,
                    int *info);

static float cgbrfs_abs(float _Complex value) {
    return sqrtf((__real__(value) * __real__(value)) + (__imag__(value) * __imag__(value)));
}

static float _Complex cgbrfs_matrix_entry(const float _Complex *ab, int ldab, int kl, int ku, int row, int col) {
    if (row < 0 || col < 0) {
        return 0.0F;
    }
    if (row < col - ku || row > col + kl) {
        return 0.0F;
    }
    return ab[(ku + row - col) + (col * ldab)];
}

static float _Complex cgbrfs_op_entry(char trans, const float _Complex *ab, int ldab, int kl, int ku, int row,
                                      int col) {
    if (trans == 'N' || trans == 'n') {
        return cgbrfs_matrix_entry(ab, ldab, kl, ku, row, col);
    }

    {
        float _Complex entry = cgbrfs_matrix_entry(ab, ldab, kl, ku, col, row);

        if (trans == 'C' || trans == 'c') {
            return conjf(entry);
        }
        return entry;
    }
}

LAPACK_KERNEL FBR_EXPORT void cgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    int n_val = *n;
    int kl_val = *kl;
    int ku_val = *ku;
    int nrhs_val = *nrhs;
    int ldab_val = *ldab;
    int ldafb_val = *ldafb;
    int ldb_val = *ldb;
    int ldx_val = *ldx;
    int min_ldab = kl_val + ku_val + 1;
    int min_ldafb = (2 * kl_val) + ku_val + 1;
    int min_ldb = (n_val > 1) ? n_val : 1;
    int one = 1;
    const char trans_v = *trans;

    (void)rwork;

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
        float _Complex *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        float _Complex *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;
        int solve_info = 0;

        ferr[rhs] = 0.0F;
        berr[rhs] = 0.0F;

        for (int row = 0; row < n_val; ++row) {
            float _Complex ax = 0.0F;
            float denom = cgbrfs_abs(b_rhs[row]);

            for (int col = 0; col < n_val; ++col) {
                const float _Complex entry = cgbrfs_op_entry(trans_v, ab, ldab_val, kl_val, ku_val, row, col);

                ax += entry * x_rhs[col];
                denom += cgbrfs_abs(entry) * cgbrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0F) {
                const float ratio = cgbrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cgbrfs_abs(work[row]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        cgbtrs_(trans, n, kl, ku, &one, afb, ldafb, ipiv, work, &n_val, &solve_info);
        if (solve_info != 0) {
            *info = solve_info;
            return;
        }

        for (int row = 0; row < n_val; ++row) {
            const float correction_abs = cgbrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cgbrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = cgbrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

