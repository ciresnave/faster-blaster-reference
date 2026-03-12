/* slantb - single precision triangular matrix norm (simplified: treated as dense triangular) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float slantb_(char *norm, char *uplo, int *n, float *a, int *lda) {
    int nn = *n, ld = *lda;
    float value = 0.0F;
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (nn == 0) {
        return 0.0F;
    }

    if (*norm == 'M' || *norm == 'm') {
        for (int j = 0; j < nn; j++) {
            int imin = upper ? 0 : j;
            int imax = upper ? j : nn - 1;
            for (int i = imin; i <= imax; i++) {
                float mag = fabsf(a[i + j * ld]);
                if (mag > value) { value = mag; }
            }
        }
    } else if (*norm == 'O' || *norm == 'o' || *norm == '1') {
        for (int j = 0; j < nn; j++) {
            int imin = upper ? 0 : j;
            int imax = upper ? j : nn - 1;
            float colsum = 0.0F;
            for (int i = imin; i <= imax; i++) { colsum += fabsf(a[i + j * ld]); }
            if (colsum > value) { value = colsum; }
        }
    } else if (*norm == 'I' || *norm == 'i') {
        for (int i = 0; i < nn; i++) {
            int jmin = upper ? i : 0;
            int jmax = upper ? nn - 1 : i;
            float rowsum = 0.0F;
            for (int j = jmin; j <= jmax; j++) { rowsum += fabsf(a[i + j * ld]); }
            if (rowsum > value) { value = rowsum; }
        }
    } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
        float scale = 0.0F, sumsq = 1.0F;
        for (int j = 0; j < nn; j++) {
            int imin = upper ? 0 : j;
            int imax = upper ? j : nn - 1;
            for (int i = imin; i <= imax; i++) {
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

/* slantb: no-underscore C alias */
LAPACK_AUX FBR_EXPORT float slantb(char *norm, char *uplo, int *n, float *a, int *lda) {
    return slantb_(norm, uplo, n, a, lda);
}
