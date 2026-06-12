/**
 * @file sgecon.c
 * @brief Reference implementation of SGECON (Single general condition estimate)
 *
 * Estimates the reciprocal condition number of a general matrix A (after LU factorization).
 * Uses direct column solves with L and U to estimate ||A^{-1}||.
 */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_KERNEL FBR_EXPORT void sgecon_(const char *norm_ch, int *n, const float *a, int *lda, float *anorm, float *rcond,
                                      float *work, int *iwork, int *info) {
    int nn = *n;
    int lda_v = *lda;
    int min_lda = (nn > 1) ? nn : 1;
    int is_one_norm;
    int singular = 0;
    float ainv_norm = 0.0f;
    float *row_sums = NULL;

    (void)iwork;

    *info = 0;
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (!norm_ch || (*norm_ch != '1' && *norm_ch != 'O' && *norm_ch != 'o' && *norm_ch != 'I' && *norm_ch != 'i')) {
        *info = -1;
        return;
    }
    is_one_norm = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    if (nn < 0) {
        *info = -2;
        return;
    }
    if (lda_v < min_lda) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0F) {
        *info = -5;
        return;
    }
    *rcond = 0.0f;
    if (*anorm == 0) return;

    if (!is_one_norm) {
        row_sums = (float *)calloc((size_t)nn, sizeof(*row_sums));
        if (!row_sums) {
            return;
        }
    }

    /* Estimate ||A^{-1}|| using the LU decomposition stored in a */
    /* Solve L*U*x = e_j for each unit basis vector */
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (float)1 : (float)0;
        /* Forward solve L*y = e_col (L is unit lower triangular) */
        for (int i = 0; i < nn; i++) {
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }
        /* Backward solve U*x = y */
        for (int i = nn - 1; i >= 0; i--) {
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (a[i + i * lda_v] == 0.0f) {
                singular = 1;
                break;
            }
            work[i] /= a[i + i * lda_v];
        }
        if (singular) {
            break;
        }
        if (is_one_norm) {
            float xnorm = 0.0f;
            for (int i = 0; i < nn; i++)
                xnorm += fabsf(work[i]);
            if (xnorm > ainv_norm)
                ainv_norm = xnorm;
        } else {
            for (int i = 0; i < nn; i++)
                row_sums[i] += fabsf(work[i]);
        }
    }

    if (!singular && !is_one_norm) {
        for (int i = 0; i < nn; i++) {
            if (row_sums[i] > ainv_norm)
                ainv_norm = row_sums[i];
        }
    }

    free(row_sums);
    if (singular) {
        *rcond = 0.0f;
        return;
    }

    *rcond = (ainv_norm > 0.0f) ? (float)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : 0.0f;
    if (*rcond > 1.0f) {
        *rcond = 1.0f;
    }
}
