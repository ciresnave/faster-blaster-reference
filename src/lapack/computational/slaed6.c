/* slaed6 - Solve the three-pole secular equation */
#include <blas_reference.h>

#include <math.h>

static float fb_slaed6_eval(float rho, const float *d, const float *z, float x) {
    return rho + (z[0] / (d[0] - x)) + (z[1] / (d[1] - x)) + (z[2] / (d[2] - x));
}

LAPACK_KERNEL FBR_EXPORT void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit,
                                      float *tau, int *info) {
    const float eps = 1.0e-6F;
    float lower = 0.0F;
    float upper = 0.0F;
    float f_lower = 0.0F;
    float f_upper = 0.0F;
    float mid = 0.0F;
    (void)kniter;
    (void)finit;

    *info = 0;
    if (*kniter < 0) {
        *info = -1;
        return;
    }
    if (*rho < 0.0F) {
        *info = -3;
        return;
    }

    if (*orgati != 0) {
        lower = d[1] + eps;
        upper = d[2] - eps;
    } else {
        lower = d[0] + eps;
        upper = d[1] - eps;
    }

    f_lower = fb_slaed6_eval(*rho, d, z, lower);
    f_upper = fb_slaed6_eval(*rho, d, z, upper);
    if ((f_lower == 0.0F) || (f_upper == 0.0F)) {
        *tau = (f_lower == 0.0F) ? lower : upper;
        return;
    }
    if ((f_lower > 0.0F) == (f_upper > 0.0F)) {
        *info = 1;
        *tau = 0.5F * (lower + upper);
        return;
    }

    for (int iter = 0; iter < 80; ++iter) {
        float f_mid = 0.0F;
        mid = 0.5F * (lower + upper);
        f_mid = fb_slaed6_eval(*rho, d, z, mid);
        if (fabsf(f_mid) <= 1.0e-5F || fabsf(upper - lower) <= 1.0e-6F * fmaxf(1.0F, fabsf(mid))) {
            *tau = mid;
            return;
        }
        if ((f_lower > 0.0F) != (f_mid > 0.0F)) {
            upper = mid;
            f_upper = f_mid;
        } else {
            lower = mid;
            f_lower = f_mid;
        }
    }

    *info = 1;
    *tau = mid;
}
