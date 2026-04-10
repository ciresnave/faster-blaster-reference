#include <blas_reference.h>

static void fb_dlarrd_fill_gers(const int *n, const double *d, const double *e, double *gers) {
    if (gers == NULL) {
        return;
    }
    for (int i = 0; i < *n; ++i) {
        double radius = 0.0;
        if (e != NULL) {
            if (i > 0) {
                radius += fabs(e[i - 1]);
            }
            if (i < *n - 1) {
                radius += fabs(e[i]);
            }
        }
        int gers_index = i * 2;
        gers[gers_index] = d[i] - radius;
        gers[gers_index + 1] = d[i] + radius;
    }
}

LAPACK_AUX FBR_EXPORT void dlarrd_(const char *range, const char *order, const int *n, const double *vl,
                                   const double *vu, const int *il, const int *iu, double *gers, const double *reltol,
                                   const double *d, const double *e, const double *e2, const double *pivmin,
                                   int *nsplit, int *isplit, int *m, double *w, double *werr, double *wl, double *wu,
                                   int *iblock, int *indexw, double *work, int *iwork, int *info) {
    (void)e2;
    (void)order;
    (void)work;
    (void)iwork;

    *info = 0;
    *m = 0;
    *nsplit = 0;
    *wl = 0.0;
    *wu = 0.0;

    if (*range != 'A' && *range != 'a' && *range != 'V' && *range != 'v' && *range != 'I' && *range != 'i') {
        *info = -1;
        return;
    }
    if (*order != 'B' && *order != 'b' && *order != 'E' && *order != 'e') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if ((*range == 'V' || *range == 'v') && *vl > *vu) {
        *info = -5;
        return;
    }
    if ((*range == 'I' || *range == 'i') && (*il < 1 || *iu < *il || *iu > *n)) {
        *info = -6;
        return;
    }
    if (*n == 0) {
        return;
    }

    fb_dlarrd_fill_gers(n, d, e, gers);
    *nsplit = 1;
    isplit[0] = *n;

    int start = 0;
    int stop = *n - 1;
    if (*range == 'I' || *range == 'i') {
        start = *il - 1;
        stop = *iu - 1;
    }

    for (int i = 0; i < *n; ++i) {
        int include = 0;
        if (*range == 'A' || *range == 'a') {
            include = 1;
        } else if (*range == 'V' || *range == 'v') {
            include = (d[i] > *vl && d[i] <= *vu);
        } else {
            include = (i >= start && i <= stop);
        }

        if (include) {
            w[*m] = d[i];
            werr[*m] = (fabs(d[i]) * *reltol) + *pivmin;
            iblock[*m] = 1;
            indexw[*m] = i + 1;
            (*m)++;
        }
    }

    if (*m > 0) {
        *wl = w[0];
        *wu = w[*m - 1];
    } else if (*range == 'V' || *range == 'v') {
        *wl = *vl;
        *wu = *vu;
    }
}
