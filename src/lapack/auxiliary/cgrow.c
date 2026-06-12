/* cgrow - Complex single-precision growth estimation */
#include <blas_reference.h>
#include <math.h>


static float fb_cgrow_entry_abs(const float *matrix, int row, int col, int ld) {
    int idx = 2 * (row + (col * ld));
    float re = matrix[idx];
    float im = matrix[idx + 1];
    return hypotf(re, im);
}

LAPACK_AUX FBR_EXPORT void cgrow_(const int *n, const float *a, const int *lda, const float *afb, const int *ldafb,
                                  const int *ipiv, float *grow) {
    int nn;
    int lda_value;
    int ldafb_value;
    float max_orig = 0.0F;
    float max_fact = 0.0F;

    (void)ipiv;

    if (!n || !lda || !ldafb || !grow) {
        return;
    }

    nn = *n;
    if (nn < 0) {
        return;
    }
    if (nn == 0) {
        *grow = 1.0F;
        return;
    }

    lda_value = *lda;
    ldafb_value = *ldafb;
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < nn; i++) {
            float orig = fb_cgrow_entry_abs(a, i, j, lda_value);
            float fact = fb_cgrow_entry_abs(afb, i, j, ldafb_value);
            if (orig > max_orig) {
                max_orig = orig;
            }
            if (fact > max_fact) {
                max_fact = fact;
            }
        }
    }

    *grow = (max_fact > 0.0F) ? (max_orig / max_fact) : 1.0F;
}
