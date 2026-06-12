#include <blas_reference.h>

extern void xerbla_(char *srname, int *info);
extern void slarrd_(const char *range, const char *order, const int *n, const float *vl, const float *vu, const int *il,
                    const int *iu, float *gers, const float *reltol, const float *d, const float *e, const float *e2,
                    const float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wl, float *wu,
                    int *iblock, int *indexw, float *work, int *iwork, int *info);

static char fb_slarre_lower(char value) {
    if (value >= 'A' && value <= 'Z') {
        return (char)(value - 'A' + 'a');
    }
    return value;
}

static float fb_slarre_abs(float value) {
    return (value < 0.0F) ? -value : value;
}

static int fb_slarre_detect_splits(int n, float *e, float *e2, float spltol, int *isplit) {
    const float threshold = fb_slarre_abs(spltol);
    int split_count = 0;

    for (int index = 0; index < n - 1; ++index) {
        if (fb_slarre_abs(e[index]) <= threshold) {
            e[index] = 0.0F;
            if (e2 != NULL) {
                e2[index] = 0.0F;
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
        e[n - 1] = 0.0F;
    }
    if (e2 != NULL) {
        e2[n - 1] = 0.0F;
    }
    return split_count + 1;
}

static void fb_slarre_fill_wgap(int count, const float *w, const int *iblock, const float *werr, float *wgap) {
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

LAPACK_AUX FBR_EXPORT void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e,
                                   float *e2, float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit,
                                   int *m, float *w, float *werr, float *wgap, int *iblock, int *indexw, float *gers,
                                   float *pivmin, float *work, int *iwork, int *info) {
    char srname[] = "SLARRE";
    const char mode = fb_slarre_lower(*range);
    char order = 'B';
    float lower = *vl;
    float upper = *vu;
    float selected_lower = 0.0F;
    float selected_upper = 0.0F;
    float local_pivmin = 0.0F;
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
        *pivmin = 0.0F;
        return;
    }

    *nsplit = fb_slarre_detect_splits(*n, e, e2, *spltol, isplit);
    for (int index = 0; index < *n - 1; ++index) {
        const float offdiag = fb_slarre_abs(e[index]);
        if (offdiag > 0.0F && (local_pivmin == 0.0F || offdiag < local_pivmin)) {
            local_pivmin = offdiag;
        }
    }
    *pivmin = local_pivmin;

    slarrd_(range, &order, n, &lower, &upper, il, iu, gers, rtol2, d, e, e2, pivmin, nsplit, isplit, m, w, werr,
            &selected_lower, &selected_upper, iblock, indexw, work, iwork, &larrd_info);
    if (larrd_info != 0) {
        *info = -1;
        return;
    }

    fb_slarre_fill_wgap(*m, w, iblock, werr, wgap);
    *vl = selected_lower;
    *vu = selected_upper;
    if (work != NULL) {
        work[0] = selected_lower;
    }
    if (iwork != NULL) {
        iwork[0] = *m;
    }
}
