#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond,
                                   double *amax, char *equed) {
    const double thresh = 0.1;
    const double small = 1.0e-290;
    const double large = 1.0e290;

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
            const double cj = s[j];
            for (int i = 0; i < j; ++i) {
                a[i + (j * *lda)] *= cj * s[i];
            }
            a[j + (j * *lda)] = (cj * cj * creal(a[j + (j * *lda)])) + (0.0 * _Complex_I);
        }
        return;
    }

    for (int j = 0; j < *n; ++j) {
        const double cj = s[j];
        a[j + (j * *lda)] = (cj * cj * creal(a[j + (j * *lda)])) + (0.0 * _Complex_I);
        for (int i = j + 1; i < *n; ++i) {
            a[i + (j * *lda)] *= cj * s[i];
        }
    }
}
