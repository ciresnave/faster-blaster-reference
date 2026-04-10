#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void claqsb_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *s, float *scond,
                                   float *amax, char *equed) {
    const float thresh = 0.1F;
    const float small = 1.1754944e-38F;
    const float large = 3.4028235e+38F;

    if (equed == NULL) {
        return;
    }

    *equed = 'N';

    if (uplo == NULL || n == NULL || kd == NULL || ab == NULL || ldab == NULL || s == NULL || scond == NULL ||
        amax == NULL) {
        return;
    }

    if (*n <= 0 || *kd < 0 || *ldab < (*kd + 1)) {
        return;
    }

    if (*scond >= thresh && *amax >= small && *amax <= large) {
        return;
    }

    *equed = 'Y';

    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = 0; j < *n; ++j) {
            int i_start = j - *kd;
            if (i_start < 0) {
                i_start = 0;
            }
            for (int i = i_start; i <= j; ++i) {
                int row = *kd + i - j;
                ab[row + (j * (*ldab))] *= s[i] * s[j];
            }
        }
        return;
    }

    for (int j = 0; j < *n; ++j) {
        int i_end = j + *kd;
        if (i_end >= *n) {
            i_end = *n - 1;
        }
        for (int i = j; i <= i_end; ++i) {
            int row = i - j;
            ab[row + (j * (*ldab))] *= s[i] * s[j];
        }
    }
}
