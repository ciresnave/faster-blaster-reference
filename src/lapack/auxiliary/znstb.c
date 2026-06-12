/* znstb - Generate a random non-symmetric double-complex band matrix. */
#include "../../../include/complex_math_builtins.h"
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>

extern void dlaruv_(int *iseed, int *n, double *x);

static const double k_fb_twopi_d = 6.2831853071795864769;

LAPACK_AUX FBR_EXPORT void znstb_(const int *n, const int *kl, const int *ku, double _Complex *ab, const int *ldab,
                                  int *iseed, const double _Complex *work, int *info) {
    if (!n || !kl || !ku || !ab || !ldab || !iseed || !info) {
        return;
    }

    *info = 0;
    if (*n <= 0) {
        return;
    }
    if (*ldab < (*kl + *ku + 1)) {
        *info = -5;
        return;
    }

    (void)work;

    for (int j = 0; j < *n; ++j) {
        const int i_min = (j - *ku >= 0) ? (j - *ku) : 0;
        const int i_max = (j + *kl < *n) ? (j + *kl) : (*n - 1);

        for (int i = i_min; i <= i_max; ++i) {
            double u[2];
            int need = 2;
            const int idx = *ku + i - j + (j * (*ldab));

            dlaruv_(iseed, &need, u);

            const double radius = u[0];
            const double angle = k_fb_twopi_d * u[1];
            ab[idx] = (radius * cos(angle)) + ((radius * sin(angle)) * _Complex_I);
        }
    }
}
