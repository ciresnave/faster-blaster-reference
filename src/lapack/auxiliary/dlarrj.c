/* dlarrj - Sturm-based refinement of eigenvalue intervals */
#include <blas_reference.h>

static double fb_dlarrj_abs(double value) {
    return (value < 0.0) ? -value : value;
}

static double fb_dlarrj_max(double left, double right) {
    return (left > right) ? left : right;
}

static double fb_dlarrj_safe_pivmin(double pivmin) {
    return (pivmin > 1.0e-30) ? pivmin : 1.0e-30;
}

static double fb_dlarrj_clamp_pivot(double pivot, double pivmin) {
    if (fb_dlarrj_abs(pivot) >= pivmin) {
        return pivot;
    }
    return -pivmin;
}

static int fb_dlarrj_sturm_count(int n, const double *d, const double *e2, double shift, double pivmin) {
    int count = 0;
    double dplus = fb_dlarrj_clamp_pivot(d[0] - shift, pivmin);

    if (dplus < 0.0) {
        ++count;
    }
    for (int index = 1; index < n; ++index) {
        dplus = fb_dlarrj_clamp_pivot((d[index] - shift) - (e2[index - 1] / dplus), pivmin);
        if (dplus < 0.0) {
            ++count;
        }
    }
    return count;
}

static int fb_dlarrj_max_iterations(double spdiam, double pivmin) {
    double ratio = ((spdiam > 0.0) ? (spdiam + pivmin) : pivmin) / pivmin;
    int iterations = 2;

    while (ratio > 1.0 && iterations < 192) {
        ratio *= 0.5;
        ++iterations;
    }
    return iterations;
}

LAPACK_AUX FBR_EXPORT void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset,
                                   double *w, double *werr, double *work, int *iwork, double *pivmin, double *spdiam,
                                   int *info) {
    int first = *ifirst;
    int last = *ilast;
    const int n_value = *n;
    const double pivmin_value = fb_dlarrj_safe_pivmin(*pivmin);
    const double rtol_value = (*rtol > 0.0) ? *rtol : 0.0;
    const double spdiam_value = (*spdiam > 0.0) ? *spdiam : pivmin_value;
    const int max_iterations = fb_dlarrj_max_iterations(spdiam_value, pivmin_value);

    (void)work;
    (void)iwork;

    *info = 0;
    if (n_value <= 0 || first > last) {
        return;
    }

    if (first < 1) {
        first = 1;
    }
    if (last > n_value) {
        last = n_value;
    }

    for (int eigen_index = first; eigen_index <= last; ++eigen_index) {
        const int w_index = eigen_index - *offset - 1;
        double half_width;
        double expansion;
        double left;
        double right;

        if (w_index < 0) {
            continue;
        }

        half_width = fb_dlarrj_abs(werr[w_index]);
        expansion = (half_width > 0.0) ? half_width : fb_dlarrj_max(pivmin_value, 0.5 * spdiam_value);
        left = w[w_index] - half_width;
        right = w[w_index] + half_width;

        for (int expand_iter = 0; expand_iter < 64; ++expand_iter) {
            if (fb_dlarrj_sturm_count(n_value, d, e2, left, pivmin_value) <= eigen_index - 1) {
                break;
            }
            left -= expansion;
            expansion *= 2.0;
        }

        expansion = (half_width > 0.0) ? half_width : fb_dlarrj_max(pivmin_value, 0.5 * spdiam_value);
        for (int expand_iter = 0; expand_iter < 64; ++expand_iter) {
            if (fb_dlarrj_sturm_count(n_value, d, e2, right, pivmin_value) >= eigen_index) {
                break;
            }
            right += expansion;
            expansion *= 2.0;
        }

        for (int iter = 0; iter < max_iterations; ++iter) {
            const double mid = 0.5 * (left + right);
            const double width = right - mid;
            const double scale = fb_dlarrj_max(fb_dlarrj_abs(left), fb_dlarrj_abs(right));

            if (width < rtol_value * scale) {
                break;
            }
            if (fb_dlarrj_sturm_count(n_value, d, e2, mid, pivmin_value) <= eigen_index - 1) {
                left = mid;
            } else {
                right = mid;
            }
        }

        w[w_index] = 0.5 * (left + right);
        werr[w_index] = right - w[w_index];
    }
}
