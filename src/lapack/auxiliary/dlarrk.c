/* dlarrk - Compute one eigenvalue of a symmetric tridiagonal matrix */
#include <blas_reference.h>
#include <float.h>

static double fb_dlarrk_abs(double value) {
    return (value < 0.0) ? -value : value;
}

static double fb_dlarrk_max(double left, double right) {
    return (left > right) ? left : right;
}

static double fb_dlarrk_safe_pivmin(double pivmin) {
    return (pivmin > 1.0e-30) ? pivmin : 1.0e-30;
}

static double fb_dlarrk_clamp_pivot(double pivot, double pivmin) {
    if (fb_dlarrk_abs(pivot) >= pivmin) {
        return pivot;
    }
    return -pivmin;
}

static int fb_dlarrk_sturm_count(int n, const double *d, const double *e2, double shift, double pivmin) {
    int negcnt = 0;
    double tmp = fb_dlarrk_clamp_pivot(d[0] - shift, pivmin);

    if (tmp <= 0.0) {
        ++negcnt;
    }
    for (int index = 1; index < n; ++index) {
        tmp = fb_dlarrk_clamp_pivot((d[index] - shift) - (e2[index - 1] / tmp), pivmin);
        if (tmp <= 0.0) {
            ++negcnt;
        }
    }
    return negcnt;
}

static int fb_dlarrk_max_iterations(double tnorm, double pivmin) {
    double ratio = (tnorm + pivmin) / pivmin;
    int iterations = 2;

    while (ratio > 1.0 && iterations < 192) {
        ratio *= 0.5;
        ++iterations;
    }
    return iterations;
}

LAPACK_AUX FBR_EXPORT void dlarrk_(int *n, int *iw, double *gl, double *gu, double *d, double *e2, double *pivmin,
                                   double *reltol, double *w, double *werr, int *info) {
    const int n_value = *n;
    const int iw_value = *iw;
    const double pivmin_value = fb_dlarrk_safe_pivmin(*pivmin);
    const double tnorm = fb_dlarrk_max(fb_dlarrk_abs(*gl), fb_dlarrk_abs(*gu));
    const double atol = 4.0 * pivmin_value;
    const double rtol = (*reltol > 0.0) ? *reltol : 0.0;
    const double eps = DBL_EPSILON;
    const int itmax = fb_dlarrk_max_iterations(tnorm, pivmin_value);
    double left;
    double right;

    if (n_value <= 0) {
        *info = 0;
        return;
    }

    *info = -1;
    left = *gl - 2.0 * tnorm * eps * (double)n_value - 4.0 * pivmin_value;
    right = *gu + 2.0 * tnorm * eps * (double)n_value + 4.0 * pivmin_value;

    for (int iter = 0; iter <= itmax; ++iter) {
        const double width = fb_dlarrk_abs(right - left);
        const double scale = fb_dlarrk_max(fb_dlarrk_abs(left), fb_dlarrk_abs(right));
        const double stop = fb_dlarrk_max(atol, fb_dlarrk_max(pivmin_value, rtol * scale));
        const double mid = 0.5 * (left + right);

        if (width < stop) {
            *info = 0;
            break;
        }
        if (fb_dlarrk_sturm_count(n_value, d, e2, mid, pivmin_value) >= iw_value) {
            right = mid;
        } else {
            left = mid;
        }
    }

    *w = 0.5 * (left + right);
    *werr = 0.5 * fb_dlarrk_abs(right - left);
}
