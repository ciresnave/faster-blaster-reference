/**
 * @file cgecon.c
 * @brief Reference implementation of CGECON (Complex single general condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void cgecon_(const char *norm_ch, int *n, const float _Complex *a, int *lda, float *anorm,
                                      float *rcond, float _Complex *work, float *rwork, int *info) {
    int nn = *n;
    int lda_v = *lda;
    int min_lda = (nn > 1) ? nn : 1;
    int is_one_norm;
    int singular = 0;
    float ainv_norm = 0.0f;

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

    for (int i = 0; i < nn; i++) {
        rwork[i] = 0.0f;
    }

    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (float _Complex)1 : (float _Complex)0;
        for (int i = 0; i < nn; i++) {
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }
        for (int i = nn - 1; i >= 0; i--) {
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (cabsf(a[i + i * lda_v]) == 0.0f) {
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
                xnorm += cabsf(work[i]);
            if (xnorm > ainv_norm)
                ainv_norm = xnorm;
        } else {
            for (int i = 0; i < nn; i++)
                rwork[i] += cabsf(work[i]);
        }
    }

    if (!singular && !is_one_norm) {
        for (int i = 0; i < nn; i++) {
            if (rwork[i] > ainv_norm)
                ainv_norm = rwork[i];
        }
    }

    if (singular) {
        *rcond = 0.0f;
        return;
    }

    *rcond = (ainv_norm > 0.0f) ? (float)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : 0.0f;
    if (*rcond > 1.0f)
        *rcond = 1.0f;
}
