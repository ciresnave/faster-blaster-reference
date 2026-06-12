/**
 * @file zgecon.c
 * @brief Reference implementation of ZGECON (Complex double general condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void zgecon_(const char *norm_ch, int *n, const double _Complex *a, int *lda, double *anorm,
                                      double *rcond, double _Complex *work, double *rwork, int *info) {
    int nn = *n;
    int lda_v = *lda;
    int min_lda = (nn > 1) ? nn : 1;
    int is_one_norm;
    int singular = 0;
    double ainv_norm = 0.0;

    *info = 0;
    if (nn == 0) {
        *rcond = 1.0;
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
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    *rcond = 0.0;
    if (*anorm == 0) return;

    for (int i = 0; i < nn; i++) {
        rwork[i] = 0.0;
    }

    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (double _Complex)1 : (double _Complex)0;
        for (int i = 0; i < nn; i++) {
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }
        for (int i = nn - 1; i >= 0; i--) {
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (cabs(a[i + i * lda_v]) == 0.0) {
                singular = 1;
                break;
            }
            work[i] /= a[i + i * lda_v];
        }
        if (singular) {
            break;
        }
        if (is_one_norm) {
            double xnorm = 0.0;
            for (int i = 0; i < nn; i++)
                xnorm += cabs(work[i]);
            if (xnorm > ainv_norm)
                ainv_norm = xnorm;
        } else {
            for (int i = 0; i < nn; i++)
                rwork[i] += cabs(work[i]);
        }
    }

    if (!singular && !is_one_norm) {
        for (int i = 0; i < nn; i++) {
            if (rwork[i] > ainv_norm)
                ainv_norm = rwork[i];
        }
    }

    if (singular) {
        *rcond = 0.0;
        return;
    }

    *rcond = (ainv_norm > 0.0) ? (double)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : 0.0;
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
