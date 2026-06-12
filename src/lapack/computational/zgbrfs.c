/**
 * @file zgbrfs.c
 * @brief Reference implementation of ZGBRFS (complex double banded general iterative refinement)
 */
#include <blas_reference.h>

extern void zgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs,
                    const double _Complex *ab, const int *ldab, const int *ipiv, double _Complex *b, const int *ldb,
                    int *info);

static double zgbrfs_abs(double _Complex value) {
    return sqrt((__real__(value) * __real__(value)) + (__imag__(value) * __imag__(value)));
}

static double _Complex zgbrfs_matrix_entry(const double _Complex *ab, int ldab, int kl, int ku, int row, int col) {
    if (row < 0 || col < 0) {
        return 0.0;
    }
    if (row < col - ku || row > col + kl) {
        return 0.0;
    }
    return ab[(ku + row - col) + (col * ldab)];
}

static double _Complex zgbrfs_op_entry(char trans, const double _Complex *ab, int ldab, int kl, int ku, int row,
                                       int col) {
    if (trans == 'N' || trans == 'n') {
        return zgbrfs_matrix_entry(ab, ldab, kl, ku, row, col);
    }

    {
        double _Complex entry = zgbrfs_matrix_entry(ab, ldab, kl, ku, col, row);

        if (trans == 'C' || trans == 'c') {
            return conj(entry);
        }
        return entry;
    }
}

LAPACK_KERNEL FBR_EXPORT void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs,
    double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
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
            ferr[rhs] = 0.0;
            berr[rhs] = 0.0;
        }
        return;
    }

    for (int rhs = 0; rhs < nrhs_val; ++rhs) {
        double _Complex *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
        double _Complex *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int solve_info = 0;

        ferr[rhs] = 0.0;
        berr[rhs] = 0.0;

        for (int row = 0; row < n_val; ++row) {
            double _Complex ax = 0.0;
            double denom = zgbrfs_abs(b_rhs[row]);

            for (int col = 0; col < n_val; ++col) {
                const double _Complex entry = zgbrfs_op_entry(trans_v, ab, ldab_val, kl_val, ku_val, row, col);

                ax += entry * x_rhs[col];
                denom += zgbrfs_abs(entry) * zgbrfs_abs(x_rhs[col]);
            }

            work[row] = b_rhs[row] - ax;
            if (denom > 0.0) {
                const double ratio = zgbrfs_abs(work[row]) / denom;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zgbrfs_abs(work[row]) > 0.0) {
                berr_val = 1.0;
            }
        }

        zgbtrs_(trans, n, kl, ku, &one, afb, ldafb, ipiv, work, &n_val, &solve_info);
        if (solve_info != 0) {
            *info = solve_info;
            return;
        }

        for (int row = 0; row < n_val; ++row) {
            const double correction_abs = zgbrfs_abs(work[row]);

            x_rhs[row] += work[row];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zgbrfs_abs(x_rhs[row]) > solution_norm) {
                solution_norm = zgbrfs_abs(x_rhs[row]);
            }
        }

        ferr[rhs] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[rhs] = berr_val;
    }
}

