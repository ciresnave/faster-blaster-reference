/* cgrow - Compute row growth factor: max_i( max_j|A[i,j]| / max_j|AF[i,j]| ) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void cgrow_(int *n, float *a, int *lda, float *af, int *ldaf, float *rowgrow) {
    int nn = *n, la = *lda, laf = *ldaf;
    float growth = 1.0f;
    if (nn <= 0 || rowgrow == 0) { if (rowgrow) *rowgrow = 1.0f; return; }
    growth = 0.0f;
    for (int i = 0; i < nn; i++) {
        float row_a = 0.0f, row_af = 0.0f;
        for (int j = 0; j < nn; j++) {
            float va = fabsf(a[i + j*la]);
            float vaf = fabsf(af[i + j*laf]);
            if (va > row_a) row_a = va;
            if (vaf > row_af) row_af = vaf;
        }
        float g = (row_af > 0.0f) ? row_a / row_af : 1.0f;
        if (g > growth) growth = g;
    }
    *rowgrow = (growth > 0.0f) ? growth : 1.0f;
}

