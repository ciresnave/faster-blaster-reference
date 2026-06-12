/**
 * @file cgerfs.c
 * @brief Reference implementation of CGERFS (complex float general iterative refinement)
 */
#include <blas_reference.h>

extern void cgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);

static float _Complex fb_cgerfs_matrix_entry(const float _Complex *a, int lda, int row, int col, char trans) {
    if (trans == 'N') {
        return a[row + (col * lda)];
    }
    if (trans == 'T') {
        return a[col + (row * lda)];
    }
    return conjf(a[col + (row * lda)]);
}

LAPACK_KERNEL FBR_EXPORT void cgerfs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda,
                                      const float _Complex *af, int *ldaf, int *ipiv, const float _Complex *b, int *ldb,
                                      float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
                                      float *rwork, int *info) {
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
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;
        int correction_info = 0;
        int one = 1;
        int solve_ldb = nn;

        for (int i = 0; i < nn; ++i) {
            float _Complex sum = 0.0F;
            float denominator = cabsf(b[i + (j * ldb_val)]);

            for (int k = 0; k < nn; ++k) {
                const float _Complex matrix_entry = fb_cgerfs_matrix_entry(a, lda_val, i, k, trans_val);

                sum += matrix_entry * x[k + (j * ldx_val)];
                denominator += cabsf(matrix_entry) * cabsf(x[k + (j * ldx_val)]);
            }

            work[i] = b[i + (j * ldb_val)] - sum;
            if (denominator > 0.0F) {
                const float ratio = cabsf(work[i]) / denominator;

                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cabsf(work[i]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        cgetrs_(&trans_val, n, &one, af, ldaf, ipiv, work, &solve_ldb, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int i = 0; i < nn; ++i) {
            const float correction_abs = cabsf(work[i]);

            x[i + (j * ldx_val)] += work[i];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cabsf(x[i + (j * ldx_val)]) > solution_norm) {
                solution_norm = cabsf(x[i + (j * ldx_val)]);
            }
        }

        berr[j] = berr_val;
        ferr[j] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
    }

    (void)rwork;
}
