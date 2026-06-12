#include <blas_reference.h>

extern void xerbla_(char *srname, int *info);
extern void dlarrd_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                    const int *il, const int *iu, double *gers, const double *reltol, const double *d, const double *e,
                    const double *e2, const double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr,
                    double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);

static char fb_dlarre_lower(char value) {
    if (value >= 'A' && value <= 'Z') {
        return (char)(value - 'A' + 'a');
    }
    return value;
}

static double fb_dlarre_abs(double value) {
    return (value < 0.0) ? -value : value;
}

static int fb_dlarre_detect_splits(int n, double *e, double *e2, double spltol, int *isplit) {
    const double threshold = fb_dlarre_abs(spltol);
    int split_count = 0;

    for (int index = 0; index < n - 1; ++index) {
        if (fb_dlarre_abs(e[index]) <= threshold) {
            e[index] = 0.0;
            if (e2 != NULL) {
                e2[index] = 0.0;
            }
            if (isplit != NULL) {
                isplit[split_count] = index + 1;
            }
            ++split_count;
        }
    }

    if (isplit != NULL) {
        isplit[split_count] = n;
    }
    if (e != NULL) {
        e[n - 1] = 0.0;
    }
    if (e2 != NULL) {
        e2[n - 1] = 0.0;
    }
    return split_count + 1;
}

static void fb_dlarre_fill_wgap(int count, const double *w, const int *iblock, const double *werr, double *wgap) {
    for (int index = 0; index < count; ++index) {
        if (index + 1 < count && iblock[index + 1] == iblock[index]) {
            wgap[index] = w[index + 1] - w[index];
        } else if (index > 0 && iblock[index - 1] == iblock[index]) {
            wgap[index] = w[index] - w[index - 1];
        } else {
            wgap[index] = werr[index];
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e,
                                   double *e2, double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit,
                                   int *m, double *w, double *werr, double *wgap, int *iblock, int *indexw,
                                   double *gers, double *pivmin, double *work, int *iwork, int *info) {
    char srname[] = "DLARRE";
    const char mode = fb_dlarre_lower(*range);
    char order = 'B';
    double lower = *vl;
    double upper = *vu;
    double selected_lower = 0.0;
    double selected_upper = 0.0;
    double local_pivmin = 0.0;
    int larrd_info = 0;

    (void)rtol1;

    *info = 0;
    if (*n < 0) {
        *info = -2;
    } else if (mode != 'a' && mode != 'v' && mode != 'i') {
        *info = -1;
    } else if (mode == 'v' && *vl >= *vu) {
        *info = -4;
    } else if (mode == 'i' && (*il < 1 || *il > *n)) {
        *info = -5;
    } else if (mode == 'i' && (*iu < *il || *iu > *n)) {
        *info = -6;
    }

    if (*info != 0) {
        int parameter = -*info;
        xerbla_(srname, &parameter);
        return;
    }

    if (*n == 0) {
        *m = 0;
        *nsplit = 0;
        *pivmin = 0.0;
        return;
    }

    *nsplit = fb_dlarre_detect_splits(*n, e, e2, *spltol, isplit);
    for (int index = 0; index < *n - 1; ++index) {
        const double offdiag = fb_dlarre_abs(e[index]);
        if (offdiag > 0.0 && (local_pivmin == 0.0 || offdiag < local_pivmin)) {
            local_pivmin = offdiag;
        }
    }
    *pivmin = local_pivmin;

    dlarrd_(range, &order, n, &lower, &upper, il, iu, gers, rtol2, d, e, e2, pivmin, nsplit, isplit, m, w, werr,
            &selected_lower, &selected_upper, iblock, indexw, work, iwork, &larrd_info);
    if (larrd_info != 0) {
        *info = -1;
        return;
    }

    fb_dlarre_fill_wgap(*m, w, iblock, werr, wgap);
    *vl = selected_lower;
    *vu = selected_upper;
    if (work != NULL) {
        work[0] = selected_lower;
    }
    if (iwork != NULL) {
        iwork[0] = *m;
    }
}
