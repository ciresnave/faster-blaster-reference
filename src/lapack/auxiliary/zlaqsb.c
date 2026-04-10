#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlaqsb_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *s,
                                   double *scond, double *amax, char *equed) {
    const double thresh = 0.1;
    const double small = 2.2250738585072014e-308;
    const double large = 1.7976931348623157e+308;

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
