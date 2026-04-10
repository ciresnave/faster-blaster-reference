#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlaqsp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax,
                                   char *equed) {
    const double thresh = 0.1;
    const double small = 2.2250738585072014e-308;
    const double large = 1.7976931348623157e+308;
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
