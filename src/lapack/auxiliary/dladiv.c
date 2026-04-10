/* dladiv - Double precision safe complex division */
#include "blas_complex.h"
#include <blas_reference.h>

extern double dlamch_(const char *cmach);

static double fb_dladiv2(double a, double b, double c, double d, double ratio, double scale) {
    if (ratio != 0.0) {
        double product = b * ratio;

        if (product != 0.0) {
            return (a + product) * scale;
        }

        return (a * scale) + (b * scale * ratio);
    }

    return (a + (d * (b / c))) * scale;
}

static void fb_dladiv1(double a, double b, double c, double d, double *p, double *q) {
    double ratio = d / c;
    double scale = 1.0 / (c + (d * ratio));

    *p = fb_dladiv2(a, b, c, d, ratio, scale);
    *q = fb_dladiv2(b, -a, c, d, ratio, scale);
}

LAPACK_AUX FBR_EXPORT void dladiv_(double *a, double *b, double *c, double *d, double *p, double *q) {
    const char overflow_code = 'O';
    const char safe_minimum_code = 'S';
    const char epsilon_code = 'E';
    const double base_scale = 2.0;
    const double half = 0.5;
    const double two = 2.0;
    double aa = *a;
    double bb = *b;
    double cc = *c;
    double dd = *d;
    double ab = fmax(fabs(*a), fabs(*b));
    double cd = fmax(fabs(*c), fabs(*d));
    double scale_factor = 1.0;
    double overflow_threshold = dlamch_(&overflow_code);
    double safe_minimum = dlamch_(&safe_minimum_code);
    double epsilon = dlamch_(&epsilon_code);
    double scale_base = base_scale / (epsilon * epsilon);

    if (ab >= (half * overflow_threshold)) {
        aa *= half;
        bb *= half;
        scale_factor *= two;
    }
    if (cd >= (half * overflow_threshold)) {
        cc *= half;
        dd *= half;
        scale_factor *= half;
    }
    if (ab <= ((safe_minimum * base_scale) / epsilon)) {
        aa *= scale_base;
        bb *= scale_base;
        scale_factor /= scale_base;
    }
    if (cd <= ((safe_minimum * base_scale) / epsilon)) {
        cc *= scale_base;
        dd *= scale_base;
        scale_factor *= scale_base;
    }

    if (fabs(*d) <= fabs(*c)) {
        fb_dladiv1(aa, bb, cc, dd, p, q);
    } else {
        fb_dladiv1(bb, aa, dd, cc, p, q);
        *q = -*q;
    }

    *p *= scale_factor;
    *q *= scale_factor;
}
