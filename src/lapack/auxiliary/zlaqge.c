#include "../../../include/complex_math_builtins.h"
#include <float.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd,
                                   double *colcnd, double *amax, char *equed) {
    const double thresh = 0.1;
    const double small = DBL_MIN;
    const double large = DBL_MAX;

    if (equed == NULL) {
        return;
    }

    *equed = 'N';

    if (m == NULL || n == NULL || a == NULL || lda == NULL || r == NULL || c == NULL || rowcnd == NULL ||
        colcnd == NULL || amax == NULL) {
        return;
    }

    if (*m <= 0 || *n <= 0 || *lda < (*m > 1 ? *m : 1)) {
        return;
    }

    if (*rowcnd >= thresh && *amax >= small && *amax <= large) {
        if (*colcnd >= thresh) {
            return;
        }

        *equed = 'C';
        for (int j = 0; j < *n; ++j) {
            const double cj = c[j];
            for (int i = 0; i < *m; ++i) {
                a[i + (j * (*lda))] *= cj;
            }
        }
        return;
    }

    if (*colcnd >= thresh) {
        *equed = 'R';
        for (int i = 0; i < *m; ++i) {
            const double ri = r[i];
            for (int j = 0; j < *n; ++j) {
                a[i + (j * (*lda))] *= ri;
            }
        }
        return;
    }

    *equed = 'B';
    for (int j = 0; j < *n; ++j) {
        const double cj = c[j];
        for (int i = 0; i < *m; ++i) {
            a[i + (j * (*lda))] *= r[i] * cj;
        }
    }
}
