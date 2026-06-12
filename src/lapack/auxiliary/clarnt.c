/* Generate random triangular matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>

extern void slaruv_(int *iseed, int *n, float *x);

static const float k_fb_twopi_f = 6.2831853071795864769F;

LAPACK_AUX FBR_EXPORT void clarnt_(const char *uplo, const char *diag, const int *n, float_complex *a, const int *lda,
                                   int *iseed, const float_complex *work, int *info) {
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
                a[i + j * (*lda)] = csetf(0.0F, 0.0F);
                continue;
            }

            if ((*diag == 'U' || *diag == 'u') && i == j) {
                a[i + j * (*lda)] = csetf(1.0F, 0.0F);
                continue;
            }

            float u[2];
            int need = 2;

            slaruv_(iseed, &need, u);

            const float radius = u[0];
            const float angle = k_fb_twopi_f * u[1];
            const float real_part = radius * cosf(angle);
            const float imag_part = radius * sinf(angle);

            a[i + j * (*lda)] = csetf(real_part, imag_part);
        }
    }
}
