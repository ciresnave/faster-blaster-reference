/**
 * @file zgrow.c
 * @brief ZGROW - Complex double-precision growth estimation
 */

#include <blas_reference.h>
#include <math.h>

static double fb_zgrow_entry_abs(const double *matrix, int row, int col, int ld) {
    int idx = 2 * (row + (col * ld));
    double re = matrix[idx];
    double im = matrix[idx + 1];
    return hypot(re, im);
}

LAPACK_AUX FBR_EXPORT void zgrow_(const int *n, const double *a, const int *lda, const double *afb, const int *ldafb,
                                  const int *ipiv, double *grow) {
    int nn;
    int lda_value;
    int ldafb_value;
    double max_orig = 0.0;
    double max_fact = 0.0;

    (void)ipiv;

    if (!n || !lda || !ldafb || !grow) {
        return;
    }

    nn = *n;
    if (nn < 0) {
        return;
    }
    if (nn == 0) {
        *grow = 1.0;
        return;
    }

    lda_value = *lda;
    ldafb_value = *ldafb;
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < nn; i++) {
            double orig = fb_zgrow_entry_abs(a, i, j, lda_value);
            double fact = fb_zgrow_entry_abs(afb, i, j, ldafb_value);
            if (orig > max_orig) {
                max_orig = orig;
            }
            if (fact > max_fact) {
                max_fact = fact;
            }
        }
    }

    *grow = (max_fact > 0.0) ? (max_orig / max_fact) : 1.0;
}
