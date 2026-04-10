/* sladiv - Safe complex division */
#include "blas_complex.h"
#include <blas_reference.h>

extern float slamch_(const char *cmach);

static float fb_sladiv2(float a, float b, float c, float d, float ratio, float scale) {
    if (ratio != 0.0F) {
        float product = b * ratio;

        if (product != 0.0F) {
            return (a + product) * scale;
        }

        return (a * scale) + (b * scale * ratio);
    }

    return (a + (d * (b / c))) * scale;
}

static void fb_sladiv1(float a, float b, float c, float d, float *p, float *q) {
    float ratio = d / c;
    float scale = 1.0F / (c + (d * ratio));

    *p = fb_sladiv2(a, b, c, d, ratio, scale);
    *q = fb_sladiv2(b, -a, c, d, ratio, scale);
}

LAPACK_AUX FBR_EXPORT void sladiv_(float *a, float *b, float *c, float *d, float *p, float *q) {
    const char overflow_code = 'O';
    const char safe_minimum_code = 'S';
    const char epsilon_code = 'E';
    const float base_scale = 2.0F;
    const float half = 0.5F;
    const float two = 2.0F;
    float aa = *a;
    float bb = *b;
    float cc = *c;
    float dd = *d;
    float ab = fmaxf(fabsf(*a), fabsf(*b));
    float cd = fmaxf(fabsf(*c), fabsf(*d));
    float scale_factor = 1.0F;
    float overflow_threshold = slamch_(&overflow_code);
    float safe_minimum = slamch_(&safe_minimum_code);
    float epsilon = slamch_(&epsilon_code);
    float scale_base = base_scale / (epsilon * epsilon);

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

    if (fabsf(*d) <= fabsf(*c)) {
        fb_sladiv1(aa, bb, cc, dd, p, q);
    } else {
        fb_sladiv1(bb, aa, dd, cc, p, q);
        *q = -*q;
    }

    *p *= scale_factor;
    *q *= scale_factor;
}
