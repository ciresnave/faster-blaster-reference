/* Generate random vectors for ZLARNV. */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdint.h>

extern void dlaruv_(int *iseed, int *n, double *x);

static const double k_fb_twopi_d = 6.2831853071795864769;

LAPACK_AUX FBR_EXPORT void zlarnv_(int *idist, int *iseed, int *n, double_complex *x) {
    double u[128];

    if (!idist || !iseed || !n || !x || *n <= 0) {
        return;
    }

    for (int iv = 0; iv < *n; iv += 64) {
        const int il = (*n - iv < 64) ? (*n - iv) : 64;
        int need = 2 * il;

        dlaruv_(iseed, &need, u);

        if (*idist == 2) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                x[iv + i] = cset((2.0 * u[base]) - 1.0, (2.0 * u[base + 1]) - 1.0);
            }
        } else if (*idist == 3) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const double radius = sqrt(-2.0 * log(u[base]));
                const double angle = k_fb_twopi_d * u[base + 1];
                x[iv + i] = cset(radius * cos(angle), radius * sin(angle));
            }
        } else if (*idist == 4) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const double radius = sqrt(u[base]);
                const double angle = k_fb_twopi_d * u[base + 1];
                x[iv + i] = cset(radius * cos(angle), radius * sin(angle));
            }
        } else if (*idist == 5) {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                const double angle = k_fb_twopi_d * u[base + 1];
                x[iv + i] = cset(cos(angle), sin(angle));
            }
        } else {
            for (int i = 0; i < il; ++i) {
                const int base = 2 * i;
                x[iv + i] = cset(u[base], u[base + 1]);
            }
        }
    }
}
