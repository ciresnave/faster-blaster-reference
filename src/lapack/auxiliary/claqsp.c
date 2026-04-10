#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void claqsp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax,
                                   char *equed) {
    const float thresh = 0.1F;
    const float small = 1.1754944e-38F;
    const float large = 3.4028235e+38F;
    int packed_index = 0;

    if (equed == NULL) {
        return;
    }

    *equed = 'N';

    if (uplo == NULL || n == NULL || ap == NULL || s == NULL || scond == NULL || amax == NULL) {
        return;
    }

    if (*n <= 0) {
        return;
    }

    if (*scond >= thresh && *amax >= small && *amax <= large) {
        return;
    }

    *equed = 'Y';

    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = 0; j < *n; ++j) {
            for (int i = 0; i <= j; ++i) {
                ap[packed_index] *= s[i] * s[j];
                ++packed_index;
            }
        }
        return;
    }

    for (int j = 0; j < *n; ++j) {
        for (int i = j; i < *n; ++i) {
            ap[packed_index] *= s[i] * s[j];
            ++packed_index;
        }
    }
}
