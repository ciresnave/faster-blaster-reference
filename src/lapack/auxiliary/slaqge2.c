/**
 * @file slaqge2.c
 * @brief SLAQGE2 - Equilibrate general matrix (improved variant)
 * Similar to SLAQGE but with refined algorithm
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqge2_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd,
                                    float *colcnd, float *amax, char *equed) {
    const float thresh = 0.1f;
    const float large = 3.4028235e+38f;
    const float small = 1.1754944e-38f;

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
        for (int j = 0; j < *n; j++) {
            const float cj = c[j];
            for (int i = 0; i < *m; i++) {
                a[i + (j * (*lda))] *= cj;
            }
        }
        return;
    }

    if (*colcnd >= thresh) {
        *equed = 'R';
        for (int i = 0; i < *m; i++) {
            const float ri = r[i];
            for (int j = 0; j < *n; j++) {
                a[i + (j * (*lda))] *= ri;
            }
        }
        return;
    }

    *equed = 'B';
    for (int j = 0; j < *n; j++) {
        const float cj = c[j];
        for (int i = 0; i < *m; i++) {
            a[i + (j * (*lda))] *= r[i] * cj;
        }
    }
}
