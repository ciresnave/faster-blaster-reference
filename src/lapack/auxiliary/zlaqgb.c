#include "../../../include/complex_math_builtins.h"
#include <float.h>
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                        double *rowcnd, double *colcnd, double *amax, char *equed) {
    const double thresh = 0.1;
    const double small = DBL_MIN;
    const double large = DBL_MAX;

    if (equed == 0) {
        return;
    }

    *equed = 'N';

    if (m == 0 || n == 0 || kl == 0 || ku == 0 || ab == 0 || ldab == 0 || r == 0 || c == 0 || rowcnd == 0 || colcnd == 0 ||
        amax == 0) {
        return;
    }

    if (*m <= 0 || *n <= 0) {
        return;
    }

    if (*kl < 0 || *ku < 0 || *ldab < (*kl + *ku + 1)) {
        return;
    }

    if (*rowcnd >= thresh && *amax >= small && *amax <= large) {
        if (*colcnd >= thresh) {
            return;
        }

        *equed = 'C';
        for (int j = 0; j < *n; ++j) {
            const double cj = c[j];
            const int i_start = (j - *ku) > 0 ? (j - *ku) : 0;
            const int i_end = (j + *kl) < (*m - 1) ? (j + *kl) : (*m - 1);
            for (int i = i_start; i <= i_end; ++i) {
                const int band_row = *ku + i - j;
                ab[band_row + (j * (*ldab))] *= cj;
            }
        }
        return;
    }

    if (*colcnd >= thresh) {
        *equed = 'R';
        for (int j = 0; j < *n; ++j) {
            const int i_start = (j - *ku) > 0 ? (j - *ku) : 0;
            const int i_end = (j + *kl) < (*m - 1) ? (j + *kl) : (*m - 1);
            for (int i = i_start; i <= i_end; ++i) {
                const int band_row = *ku + i - j;
                ab[band_row + (j * (*ldab))] *= r[i];
            }
        }
        return;
    }

    *equed = 'B';
    for (int j = 0; j < *n; ++j) {
        const double cj = c[j];
        const int i_start = (j - *ku) > 0 ? (j - *ku) : 0;
        const int i_end = (j + *kl) < (*m - 1) ? (j + *kl) : (*m - 1);
        for (int i = i_start; i <= i_end; ++i) {
            const int band_row = *ku + i - j;
            ab[band_row + (j * (*ldab))] *= r[i] * cj;
        }
    }
}
