/**
 * @file zgerfs.c
 * @brief Reference implementation of ZGERFS (complex double general iterative refinement)
 */
#include <blas_reference.h>

extern void zgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);

static double _Complex fb_zgerfs_matrix_entry(const double _Complex *a, int lda, int row, int col, char trans) {
    if (trans == 'N') {
        return a[row + (col * lda)];
    }
    if (trans == 'T') {
        return a[col + (row * lda)];
    }
    return conj(a[col + (row * lda)]);
}

LAPACK_KERNEL FBR_EXPORT void zgerfs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda,
                                      const double _Complex *af, int *ldaf, int *ipiv, const double _Complex *b,
                                      int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                                      double _Complex *work, double *rwork, int *info) {
    int nn;
    int nrhs_val;
    int lda_val;
    int ldaf_val;
    int ldb_val;
    int ldx_val;
    char trans_val;

    if (!info) {
        return;
    }

    nn = *n;
    nrhs_val = *nrhs;
    lda_val = *lda;
    ldaf_val = *ldaf;
    ldb_val = *ldb;
    ldx_val = *ldx;
    trans_val = trans ? *trans : '\0';
    if (trans_val >= 'a' && trans_val <= 'z') {
        trans_val = (char)(trans_val - ('a' - 'A'));
    }

    *info = 0;
    if (trans_val != 'N' && trans_val != 'T' && trans_val != 'C') {
        *info = -1;
    } else if (nn < 0) {
        *info = -2;
    } else if (nrhs_val < 0) {
        *info = -3;
    } else if (lda_val < ((nn > 0) ? nn : 1)) {
        *info = -5;
    } else if (ldaf_val < ((nn > 0) ? nn : 1)) {
        *info = -7;
    } else if (ldb_val < ((nn > 0) ? nn : 1)) {
        *info = -10;
    } else if (ldx_val < ((nn > 0) ? nn : 1)) {
        *info = -12;
    }
    if (*info != 0) {
        return;
    }
    if (nn == 0 || nrhs_val == 0) {
        return;
    }
    if (!a || !af || !ipiv || !b || !x || !ferr || !berr || !work) {
        return;
    }

    for (int j = 0; j < nrhs_val; ++j) {
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;
        int correction_info = 0;
        int one = 1;
        int solve_ldb = nn;

        for (int i = 0; i < nn; ++i) {
            double _Complex sum = 0.0;
            double denominator = cabs(b[i + (j * ldb_val)]);

            for (int k = 0; k < nn; ++k) {
                const double _Complex matrix_entry = fb_zgerfs_matrix_entry(a, lda_val, i, k, trans_val);

                sum += matrix_entry * x[k + (j * ldx_val)];
                denominator += cabs(matrix_entry) * cabs(x[k + (j * ldx_val)]);
            }

            work[i] = b[i + (j * ldb_val)] - sum;
            if (denominator > 0.0) {
                const double ratio = cabs(work[i]) / denominator;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cabs(work[i]) > 0.0) {
                berr_val = 1.0;
            }
        }

        zgetrs_(&trans_val, n, &one, af, ldaf, ipiv, work, &solve_ldb, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int i = 0; i < nn; ++i) {
            const double correction_abs = cabs(work[i]);

            x[i + (j * ldx_val)] += work[i];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cabs(x[i + (j * ldx_val)]) > solution_norm) {
                solution_norm = cabs(x[i + (j * ldx_val)]);
            }
        }

        berr[j] = berr_val;
        ferr[j] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
    }

    (void)rwork;
}
