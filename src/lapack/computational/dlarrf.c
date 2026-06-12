/* dlarrf - build a shifted LDL^T representation around an isolated cluster edge */
#include <blas_reference.h>
#include <stdint.h>


extern void xerbla_(char *srname, int *info);

static double fb_dlarrf_abs(double value) {
    return (value < 0.0) ? -value : value;
}

static double fb_dlarrf_max(double left, double right) {
    return (left > right) ? left : right;
}

static double fb_dlarrf_clamp_pivot(double pivot, double pivmin) {
    if (pivmin <= 0.0 || fb_dlarrf_abs(pivot) >= pivmin) {
        return pivot;
    }
    return (pivot < 0.0) ? -pivmin : pivmin;
}

static void fb_dlarrf_factor_shifted_ldlt(int n, const double *d, const double *ld, double sigma, double pivmin,
                                          double *dplus, double *lplus, double *work) {
    double pivot = fb_dlarrf_clamp_pivot(d[0] - sigma, pivmin);

    dplus[0] = pivot;
    if (work != NULL) {
        work[0] = pivot;
    }

    for (int index = 0; index < n - 1; ++index) {
        lplus[index] = (pivot != 0.0) ? (ld[index] / pivot) : 0.0;
        pivot = fb_dlarrf_clamp_pivot((d[index + 1] - sigma) - (ld[index] * lplus[index]), pivmin);
        dplus[index + 1] = pivot;
        if (work != NULL) {
            work[index + 1] = pivot;
        }
    }

    if (lplus != NULL) {
        lplus[n - 1] = 0.0;
    }
}

LAPACK_KERNEL FBR_EXPORT void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w,
                                      double *wgap, double *werr, double *spdiam, double *clgapl, double *clgapr,
                                      double *pivmin, double *sigma, double *dplus, double *lplus, double *work,
                                      int *info) {
    char srname[] = "DLARRF";
    const int nn = *n;
    const int cluster_start = *clstrt - 1;
    const int cluster_end = *clend - 1;
    double left_gap;
    double right_gap;
    double left_delta;
    double right_delta;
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
        *sigma = 0.0;
        return;
    }

    left_gap = (*clgapl > 0.0) ? *clgapl : 0.0;
    right_gap = (*clgapr > 0.0) ? *clgapr : 0.0;
    if (cluster_start == 0) {
        left_gap = 0.0;
    }
    if (cluster_end == nn - 1) {
        right_gap = 0.0;
    }
    if (left_gap == 0.0 && right_gap == 0.0) {
        left_gap = (*spdiam > 0.0) ? *spdiam : 1.0;
        right_gap = left_gap;
    }

    left_delta = fb_dlarrf_max((*pivmin > 0.0) ? *pivmin : 0.0, 0.25 * left_gap);
    right_delta = fb_dlarrf_max((*pivmin > 0.0) ? *pivmin : 0.0, 0.25 * right_gap);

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

    fb_dlarrf_factor_shifted_ldlt(nn, d, ld, *sigma, *pivmin, dplus, lplus, work);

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
