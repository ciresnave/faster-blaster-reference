/* slarrf - build a shifted LDL^T representation around an isolated cluster edge */
#include <blas_reference.h>
#include <stdint.h>


extern void xerbla_(char *srname, int *info);

static float fb_slarrf_abs(float value) {
    return (value < 0.0F) ? -value : value;
}

static float fb_slarrf_max(float left, float right) {
    return (left > right) ? left : right;
}

static float fb_slarrf_clamp_pivot(float pivot, float pivmin) {
    if (pivmin <= 0.0F || fb_slarrf_abs(pivot) >= pivmin) {
        return pivot;
    }
    return (pivot < 0.0F) ? -pivmin : pivmin;
}

static void fb_slarrf_factor_shifted_ldlt(int n, const float *d, const float *ld, float sigma, float pivmin,
                                          float *dplus, float *lplus, float *work) {
    float pivot = fb_slarrf_clamp_pivot(d[0] - sigma, pivmin);

    dplus[0] = pivot;
    if (work != NULL) {
        work[0] = pivot;
    }

    for (int index = 0; index < n - 1; ++index) {
        lplus[index] = (pivot != 0.0F) ? (ld[index] / pivot) : 0.0F;
        pivot = fb_slarrf_clamp_pivot((d[index + 1] - sigma) - (ld[index] * lplus[index]), pivmin);
        dplus[index + 1] = pivot;
        if (work != NULL) {
            work[index + 1] = pivot;
        }
    }

    if (lplus != NULL) {
        lplus[n - 1] = 0.0F;
    }
}

LAPACK_KERNEL FBR_EXPORT void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w,
                                      float *wgap, float *werr, float *spdiam, float *clgapl, float *clgapr,
                                      float *pivmin, float *sigma, float *dplus, float *lplus, float *work, int *info) {
    char srname[] = "SLARRF";
    const int nn = *n;
    const int cluster_start = *clstrt - 1;
    const int cluster_end = *clend - 1;
    float left_gap;
    float right_gap;
    float left_delta;
    float right_delta;
    int use_left;

    (void)l;

    *info = 0;
    if (nn < 0) {
        *info = -1;
    } else if (*clstrt < 1 || *clstrt > nn) {
        *info = -5;
    } else if (*clend < *clstrt || *clend > nn) {
        *info = -6;
    }

    if (*info != 0) {
        int parameter = -*info;
        xerbla_(srname, &parameter);
        return;
    }

    if (nn == 0) {
        *sigma = 0.0F;
        return;
    }

    left_gap = (*clgapl > 0.0F) ? *clgapl : 0.0F;
    right_gap = (*clgapr > 0.0F) ? *clgapr : 0.0F;
    if (cluster_start == 0) {
        left_gap = 0.0F;
    }
    if (cluster_end == nn - 1) {
        right_gap = 0.0F;
    }
    if (left_gap == 0.0F && right_gap == 0.0F) {
        left_gap = (*spdiam > 0.0F) ? *spdiam : 1.0F;
        right_gap = left_gap;
    }

    left_delta = fb_slarrf_max((*pivmin > 0.0F) ? *pivmin : 0.0F, 0.25F * left_gap);
    right_delta = fb_slarrf_max((*pivmin > 0.0F) ? *pivmin : 0.0F, 0.25F * right_gap);

    if (cluster_start == 0) {
        use_left = 0;
    } else if (cluster_end == nn - 1) {
        use_left = 1;
    } else {
        use_left = (left_gap >= right_gap);
    }

    if (use_left) {
        *sigma = (w[cluster_start] - werr[cluster_start]) - left_delta;
    } else {
        *sigma = (w[cluster_end] + werr[cluster_end]) + right_delta;
    }

    fb_slarrf_factor_shifted_ldlt(nn, d, ld, *sigma, *pivmin, dplus, lplus, work);

    if (wgap != NULL) {
        if (use_left) {
            wgap[cluster_start] = left_gap;
        } else {
            wgap[cluster_end] = right_gap;
        }
    }
    if (work != NULL) {
        work[0] = *sigma;
    }
}
