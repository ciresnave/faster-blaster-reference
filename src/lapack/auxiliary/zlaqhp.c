#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlaqhp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax,
                                   char *equed) {
    const double thresh = 0.1;
    const double small = 1.0e-290;
    const double large = 1.0e290;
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
            const double cj = s[j];
            for (int i = 0; i < j; ++i) {
                ap[packed_index] *= cj * s[i];
                ++packed_index;
            }
            ap[packed_index] = (cj * cj * creal(ap[packed_index])) + (0.0 * _Complex_I);
            ++packed_index;
        }
        return;
    }

    for (int j = 0; j < *n; ++j) {
        const double cj = s[j];
        ap[packed_index] = (cj * cj * creal(ap[packed_index])) + (0.0 * _Complex_I);
        ++packed_index;
        for (int i = j + 1; i < *n; ++i) {
            ap[packed_index] *= cj * s[i];
            ++packed_index;
        }
    }
}
