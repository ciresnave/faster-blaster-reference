#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void claqhp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax,
                                   char *equed) {
    const float thresh = 0.1F;
    const float small = 1.0e-30F;
    const float large = 1.0e30F;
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
            const float cj = s[j];
            for (int i = 0; i < j; ++i) {
                ap[packed_index] *= cj * s[i];
                ++packed_index;
            }
            ap[packed_index] = (cj * cj * crealf(ap[packed_index])) + (0.0F * _Complex_I);
            ++packed_index;
        }
        return;
    }

    for (int j = 0; j < *n; ++j) {
        const float cj = s[j];
        ap[packed_index] = (cj * cj * crealf(ap[packed_index])) + (0.0F * _Complex_I);
        ++packed_index;
        for (int i = j + 1; i < *n; ++i) {
            ap[packed_index] *= cj * s[i];
            ++packed_index;
        }
    }
}
