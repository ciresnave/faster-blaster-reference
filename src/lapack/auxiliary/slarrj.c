/* slarrj - Sturm-based refinement of eigenvalue intervals */
#include <blas_reference.h>

static float fb_slarrj_abs(float value) {
    return (value < 0.0F) ? -value : value;
}

static float fb_slarrj_max(float left, float right) {
    return (left > right) ? left : right;
}

static float fb_slarrj_safe_pivmin(float pivmin) {
    return (pivmin > 1.0e-20F) ? pivmin : 1.0e-20F;
}

static float fb_slarrj_clamp_pivot(float pivot, float pivmin) {
    if (fb_slarrj_abs(pivot) >= pivmin) {
        return pivot;
    }
    return -pivmin;
}

static int fb_slarrj_sturm_count(int n, const float *d, const float *e2, float shift, float pivmin) {
    int count = 0;
    float dplus = fb_slarrj_clamp_pivot(d[0] - shift, pivmin);

    if (dplus < 0.0F) {
        ++count;
    }
    for (int index = 1; index < n; ++index) {
        dplus = fb_slarrj_clamp_pivot((d[index] - shift) - (e2[index - 1] / dplus), pivmin);
        if (dplus < 0.0F) {
            ++count;
        }
    }
    return count;
}

static int fb_slarrj_max_iterations(float spdiam, float pivmin) {
    float ratio = ((spdiam > 0.0F) ? (spdiam + pivmin) : pivmin) / pivmin;
    int iterations = 2;

    while (ratio > 1.0F && iterations < 128) {
        ratio *= 0.5F;
        ++iterations;
    }
    return iterations;
}

LAPACK_AUX FBR_EXPORT void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast, float *rtol, int *offset,
                                   float *w, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                                   int *info) {
    int first = *ifirst;
    int last = *ilast;
    const int n_value = *n;
    const float pivmin_value = fb_slarrj_safe_pivmin(*pivmin);
    const float rtol_value = (*rtol > 0.0F) ? *rtol : 0.0F;
    const float spdiam_value = (*spdiam > 0.0F) ? *spdiam : pivmin_value;
    const int max_iterations = fb_slarrj_max_iterations(spdiam_value, pivmin_value);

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
        float half_width;
        float expansion;
        float left;
        float right;

        if (w_index < 0) {
            continue;
        }

        half_width = fb_slarrj_abs(werr[w_index]);
        expansion = (half_width > 0.0F) ? half_width : fb_slarrj_max(pivmin_value, 0.5F * spdiam_value);
        left = w[w_index] - half_width;
        right = w[w_index] + half_width;

        for (int expand_iter = 0; expand_iter < 64; ++expand_iter) {
            if (fb_slarrj_sturm_count(n_value, d, e2, left, pivmin_value) <= eigen_index - 1) {
                break;
            }
            left -= expansion;
            expansion *= 2.0F;
        }

        expansion = (half_width > 0.0F) ? half_width : fb_slarrj_max(pivmin_value, 0.5F * spdiam_value);
        for (int expand_iter = 0; expand_iter < 64; ++expand_iter) {
            if (fb_slarrj_sturm_count(n_value, d, e2, right, pivmin_value) >= eigen_index) {
                break;
            }
            right += expansion;
            expansion *= 2.0F;
        }

        for (int iter = 0; iter < max_iterations; ++iter) {
            const float mid = 0.5F * (left + right);
            const float width = right - mid;
            const float scale = fb_slarrj_max(fb_slarrj_abs(left), fb_slarrj_abs(right));

            if (width < rtol_value * scale) {
                break;
            }
            if (fb_slarrj_sturm_count(n_value, d, e2, mid, pivmin_value) <= eigen_index - 1) {
                left = mid;
            } else {
                right = mid;
            }
        }

        w[w_index] = 0.5F * (left + right);
        werr[w_index] = right - w[w_index];
    }
}
