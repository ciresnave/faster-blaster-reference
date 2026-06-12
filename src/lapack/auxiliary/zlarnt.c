/* Generate random double-complex triangular matrix. */
#include "../../../include/complex_math_builtins.h"
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>

extern void dlaruv_(int *iseed, int *n, double *x);

static const double k_fb_twopi_d = 6.2831853071795864769;

LAPACK_AUX FBR_EXPORT void zlarnt_(const char *uplo, const char *diag, const int *n, double _Complex *a, const int *lda,
                                   int *iseed, const double *work, int *info) {
    if (!info) {
        return;
    }

    if (!uplo) {
        *info = -1;
        return;
    }
    if (!diag) {
        *info = -2;
        return;
    }
    if (!n) {
        *info = -3;
        return;
    }
    if (!a) {
        *info = -4;
        return;
    }
    if (!lda) {
        *info = -5;
        return;
    }
    if (!iseed) {
        *info = -6;
        return;
    }

    *info = 0;

    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (*diag != 'U' && *diag != 'u' && *diag != 'N' && *diag != 'n') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -5;
        return;
    }
    if (*n == 0) {
        return;
    }

    (void)work;

    for (int j = 0; j < *n; ++j) {
        for (int i = 0; i < *n; ++i) {
            if (((*uplo == 'U' || *uplo == 'u') && i > j) || ((*uplo == 'L' || *uplo == 'l') && i < j)) {
                a[i + j * (*lda)] = cset(0.0, 0.0);
                continue;
            }

            if ((*diag == 'U' || *diag == 'u') && i == j) {
                a[i + j * (*lda)] = cset(1.0, 0.0);
                continue;
            }

            double u[2];
            int need = 2;

            dlaruv_(iseed, &need, u);

            const double radius = u[0];
            const double angle = k_fb_twopi_d * u[1];
            const double real_part = radius * cos(angle);
            const double imag_part = radius * sin(angle);

            a[i + j * (*lda)] = cset(real_part, imag_part);
        }
    }
}
