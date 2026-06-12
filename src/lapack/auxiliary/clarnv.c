/* Generate random vectors for SLARNV, DLARNV, and CLARNV. */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdint.h>

extern void slaruv_(int *iseed, int *n, float *x);
extern void dlaruv_(int *iseed, int *n, double *x);

static const float k_fb_twopi_f = 6.2831853071795864769F;
static const double k_fb_twopi_d = 6.2831853071795864769;

LAPACK_AUX FBR_EXPORT void slarnv_(int *idist, int *iseed, int *n, float *x) {
    float u[128];

    if (!idist || !iseed || !n || !x || *n <= 0) {
        return;
    }

    for (int iv = 0; iv < *n; iv += 64) {
        const int il = (*n - iv < 64) ? (*n - iv) : 64;
        int need = (*idist == 3) ? (2 * il) : il;

        slaruv_(iseed, &need, u);

        if (*idist == 2) {
            for (int i = 0; i < il; ++i) {
                x[iv + i] = (2.0F * u[i]) - 1.0F;
            }
        } else if (*idist == 3) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const float radius = sqrtf(-2.0F * logf(u[base]));
                const float angle = k_fb_twopi_f * u[base + 1];
                x[iv + i] = radius * cosf(angle);
            }
        } else {
            for (int i = 0; i < il; ++i) {
                x[iv + i] = u[i];
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlarnv_(int *idist, int *iseed, int *n, double *x) {
    double u[128];

    if (!idist || !iseed || !n || !x || *n <= 0) {
        return;
    }

    for (int iv = 0; iv < *n; iv += 64) {
        const int il = (*n - iv < 64) ? (*n - iv) : 64;
        int need = (*idist == 3) ? (2 * il) : il;

        dlaruv_(iseed, &need, u);

        if (*idist == 2) {
            for (int i = 0; i < il; ++i) {
                x[iv + i] = (2.0 * u[i]) - 1.0;
            }
        } else if (*idist == 3) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const double radius = sqrt(-2.0 * log(u[base]));
                const double angle = k_fb_twopi_d * u[base + 1];
                x[iv + i] = radius * cos(angle);
            }
        } else {
            for (int i = 0; i < il; ++i) {
                x[iv + i] = u[i];
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void clarnv_(int *idist, int *iseed, int *n, float_complex *x) {
    float u[128];

    if (!idist || !iseed || !n || !x || *n <= 0) {
        return;
    }

    for (int iv = 0; iv < *n; iv += 64) {
        const int il = (*n - iv < 64) ? (*n - iv) : 64;
        int need = 2 * il;

        slaruv_(iseed, &need, u);

        if (*idist == 2) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                x[iv + i] = csetf((2.0F * u[base]) - 1.0F, (2.0F * u[base + 1]) - 1.0F);
            }
        } else if (*idist == 3) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const float radius = sqrtf(-2.0F * logf(u[base]));
                const float angle = k_fb_twopi_f * u[base + 1];
                x[iv + i] = csetf(radius * cosf(angle), radius * sinf(angle));
            }
        } else if (*idist == 4) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const float radius = sqrtf(u[base]);
                const float angle = k_fb_twopi_f * u[base + 1];
                x[iv + i] = csetf(radius * cosf(angle), radius * sinf(angle));
            }
        } else if (*idist == 5) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const float angle = k_fb_twopi_f * u[base + 1];
                x[iv + i] = csetf(cosf(angle), sinf(angle));
            }
        } else {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                x[iv + i] = csetf(u[base], u[base + 1]);
            }
        }
    }
}
