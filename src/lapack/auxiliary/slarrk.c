/* slarrk - Compute one eigenvalue of a symmetric tridiagonal matrix */
#include <blas_reference.h>
#include <float.h>

static float fb_slarrk_abs(float value) {
    return (value < 0.0F) ? -value : value;
}

static float fb_slarrk_max(float left, float right) {
    return (left > right) ? left : right;
}

static float fb_slarrk_safe_pivmin(float pivmin) {
    return (pivmin > 1.0e-20F) ? pivmin : 1.0e-20F;
}

static float fb_slarrk_clamp_pivot(float pivot, float pivmin) {
    if (fb_slarrk_abs(pivot) >= pivmin) {
        return pivot;
    }
    return -pivmin;
}

static int fb_slarrk_sturm_count(int n, const float *d, const float *e2, float shift, float pivmin) {
    int negcnt = 0;
    float tmp = fb_slarrk_clamp_pivot(d[0] - shift, pivmin);

    if (tmp <= 0.0F) {
        ++negcnt;
    }
    for (int index = 1; index < n; ++index) {
        tmp = fb_slarrk_clamp_pivot((d[index] - shift) - (e2[index - 1] / tmp), pivmin);
        if (tmp <= 0.0F) {
            ++negcnt;
        }
    }
    return negcnt;
}

static int fb_slarrk_max_iterations(float tnorm, float pivmin) {
    float ratio = (tnorm + pivmin) / pivmin;
    int iterations = 2;

    while (ratio > 1.0F && iterations < 128) {
        ratio *= 0.5F;
        ++iterations;
    }
    return iterations;
}

LAPACK_AUX FBR_EXPORT void slarrk_(int *n, int *iw, float *gl, float *gu, float *d, float *e2, float *pivmin,
                                   float *reltol, float *w, float *werr, int *info) {
    const int n_value = *n;
    const int iw_value = *iw;
    const float pivmin_value = fb_slarrk_safe_pivmin(*pivmin);
    const float tnorm = fb_slarrk_max(fb_slarrk_abs(*gl), fb_slarrk_abs(*gu));
    const float atol = 4.0F * pivmin_value;
    const float rtol = (*reltol > 0.0F) ? *reltol : 0.0F;
    const float eps = FLT_EPSILON;
    const int itmax = fb_slarrk_max_iterations(tnorm, pivmin_value);
    float left;
    float right;

    if (n_value <= 0) {
        *info = 0;
        return;
    }

    *info = -1;
    left = *gl - 2.0F * tnorm * eps * (float)n_value - 4.0F * pivmin_value;
    right = *gu + 2.0F * tnorm * eps * (float)n_value + 4.0F * pivmin_value;

    for (int iter = 0; iter <= itmax; ++iter) {
        const float width = fb_slarrk_abs(right - left);
        const float scale = fb_slarrk_max(fb_slarrk_abs(left), fb_slarrk_abs(right));
        const float stop = fb_slarrk_max(atol, fb_slarrk_max(pivmin_value, rtol * scale));
        const float mid = 0.5F * (left + right);

        if (width < stop) {
            *info = 0;
            break;
        }
        if (fb_slarrk_sturm_count(n_value, d, e2, mid, pivmin_value) >= iw_value) {
            right = mid;
        } else {
            left = mid;
        }
    }

    *w = 0.5F * (left + right);
    *werr = 0.5F * fb_slarrk_abs(right - left);
}
