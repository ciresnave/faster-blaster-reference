/* slangb - single precision general matrix norm (simplified: no band widths, treated as dense) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float slangb_(char *norm, char *uplo, int *n, float *a, int *lda) {
    int nn = *n, ld = *lda;
    float value = 0.0F;
    (void)uplo;

    if (nn == 0) {
        return 0.0F;
    }

    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                float mag = fabsf(a[i + j * ld]);
                if (mag > value) { value = mag; }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1') {
        for (int j = 0; j < nn; j++) {
            float colsum = 0.0F;
            for (int i = 0; i < nn; i++) { colsum += fabsf(a[i + j * ld]); }
            if (colsum > value) { value = colsum; }
        }
    } else if (*norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            float rowsum = 0.0F;
            for (int j = 0; j < nn; j++) { rowsum += fabsf(a[i + j * ld]); }
            if (rowsum > value) { value = rowsum; }
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        float scale = 0.0F, sumsq = 1.0F;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < nn; i++) {
                float av = fabsf(a[i + j * ld]);
                if (av != 0.0F) {
                    if (scale < av) { sumsq = 1.0F + sumsq*(scale/av)*(scale/av); scale = av; }
                    else            { sumsq += (av/scale)*(av/scale); }
                }
            }
        }
        value = scale * sqrtf(sumsq);
    }

    return value;
}

/* slangb: no-underscore C alias */
LAPACK_AUX FBR_EXPORT float slangb(char *norm, char *uplo, int *n, float *a, int *lda) {
    return slangb_(norm, uplo, n, a, lda);
}
