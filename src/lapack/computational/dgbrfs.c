/* dgbrfs */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

extern void dgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs,
                    const double *ab, const int *ldab, const int *ipiv, double *b, const int *ldb, int *info);

static double dgbrfs_matrix_entry(const double *ab, int ldab, int kl, int ku, int row, int col) {
    if (row < 0 || col < 0) {
        return 0.0;
    }
    if (row < col - ku || row > col + kl) {
        return 0.0;
    }
    return ab[(ku + row - col) + (col * ldab)];
}

static double dgbrfs_op_entry(char trans, const double *ab, int ldab, int kl, int ku, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return dgbrfs_matrix_entry(ab, ldab, kl, ku, row, col);
    }
    return dgbrfs_matrix_entry(ab, ldab, kl, ku, col, row);
}

LAPACK_KERNEL FBR_EXPORT void dgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab,
                                      double *afb, int *ldafb, int *ipiv, double *b, int *ldb, double *x, int *ldx,
                                      double *ferr, double *berr, double *work, int *iwork, int *info) {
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
            ferr[rhs] = 0.0;
            berr[rhs] = 0.0;
        }
        return;
    }

    for (int rhs = 0; rhs < nrhs_val; ++rhs) {
        double *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        double *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int solve_info = 0;

        ferr[rhs] = 0.0;
        berr[rhs] = 0.0;

        for (int row = 0; row < n_val; ++row) {
            double ax = 0.0;
            double denom = fabs(b_rhs[row]);

            for (int col = 0; col < n_val; ++col) {
                const double entry = dgbrfs_op_entry(trans_v, ab, ldab_val, kl_val, ku_val, row, col);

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

        dgbtrs_(trans, n, kl, ku, &one, afb, ldafb, ipiv, work, &n_val, &solve_info);
        if (solve_info != 0) {
            *info = solve_info;
            return;
        }

        for (int row = 0; row < n_val; ++row) {
            const double correction_abs = fabs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (fabs(x_rhs[row]) > solution_norm) {
                solution_norm = fabs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}
