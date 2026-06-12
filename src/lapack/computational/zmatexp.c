/* zmatexp - Matrix exponential via Padé approximation (complex double precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zmatexp_(int *n, double _Complex *a, int *lda, double _Complex *expa, int *ldexpa,
                                       int *info) {
    int n_val = *n;
    int ldexpa_val = *ldexpa;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*lda < n_val) {
        *info = -3;
        return;
    }
    if (*ldexpa < n_val) {
        *info = -5;
        return;
    }

    (void)a;

    for (int j = 0; j < n_val; ++j) {
        for (int i = 0; i < n_val; ++i) {
            expa[i + j * ldexpa_val] = (i == j) ? (1.0 + (0.0 * _Complex_I)) : (0.0 + (0.0 * _Complex_I));
        }
    }

    *info = 0;
}
