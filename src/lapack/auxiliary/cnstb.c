#include <blas_reference.h>
#include <math.h>

extern void slaruv_(int *iseed, int *n, float *x);

static const float k_fb_twopi_f = 6.2831853071795864769F;

/*
 * CNSTB - Generate a random non-symmetric complex band matrix.
 */
LAPACK_AUX FBR_EXPORT void cnstb_(const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab,
                                  int *iseed, const float _Complex *work, int *info) {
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
            float u[2];
            int need = 2;
            const int idx = *ku + i - j + (j * (*ldab));

            slaruv_(iseed, &need, u);

            const float radius = u[0];
            const float angle = k_fb_twopi_f * u[1];
            ab[idx] = (radius * cosf(angle)) + ((radius * sinf(angle)) * _Complex_I);
        }
    }
}
