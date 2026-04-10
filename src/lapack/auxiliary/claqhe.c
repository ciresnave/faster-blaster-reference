#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax,
                                   char *equed) {
    const float thresh = 0.1F;
    const float small = 1.0e-30F;
    const float large = 1.0e30F;

    if (equed == NULL) {
        return;
    }

    *equed = 'N';

    if (uplo == NULL || n == NULL || a == NULL || lda == NULL || s == NULL || scond == NULL || amax == NULL) {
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
                a[i + (j * *lda)] *= cj * s[i];
            }
            a[j + (j * *lda)] = (cj * cj * crealf(a[j + (j * *lda)])) + (0.0F * _Complex_I);
        }
        return;
    }

    for (int j = 0; j < *n; ++j) {
        const float cj = s[j];
        a[j + (j * *lda)] = (cj * cj * crealf(a[j + (j * *lda)])) + (0.0F * _Complex_I);
        for (int i = j + 1; i < *n; ++i) {
            a[i + (j * *lda)] *= cj * s[i];
        }
    }
}
