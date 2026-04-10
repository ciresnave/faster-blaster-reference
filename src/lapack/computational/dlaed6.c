/* dlaed6 - Solve the three-pole secular equation */
#include <blas_reference.h>

#include <math.h>

static double fb_dlaed6_eval(double rho, const double *d, const double *z, double x) {
    return rho + (z[0] / (d[0] - x)) + (z[1] / (d[1] - x)) + (z[2] / (d[2] - x));
}

LAPACK_KERNEL FBR_EXPORT void dlaed6_(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit,
                                      double *tau, int *info) {
    const double eps = 1.0e-12;
    double lower = 0.0;
    double upper = 0.0;
    double f_lower = 0.0;
    double f_upper = 0.0;
    double mid = 0.0;
    (void)kniter;
    (void)finit;

    *info = 0;
    if (*kniter < 0) {
        *info = -1;
        return;
    }
    if (*rho < 0.0) {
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

    f_lower = fb_dlaed6_eval(*rho, d, z, lower);
    f_upper = fb_dlaed6_eval(*rho, d, z, upper);
    if ((f_lower == 0.0) || (f_upper == 0.0)) {
        *tau = (f_lower == 0.0) ? lower : upper;
        return;
    }
    if ((f_lower > 0.0) == (f_upper > 0.0)) {
        *info = 1;
        *tau = 0.5 * (lower + upper);
        return;
    }

    for (int iter = 0; iter < 80; ++iter) {
        double f_mid = 0.0;
        mid = 0.5 * (lower + upper);
        f_mid = fb_dlaed6_eval(*rho, d, z, mid);
        if (fabs(f_mid) <= 1.0e-12 || fabs(upper - lower) <= 1.0e-12 * fmax(1.0, fabs(mid))) {
            *tau = mid;
            return;
        }
        if ((f_lower > 0.0) != (f_mid > 0.0)) {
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
