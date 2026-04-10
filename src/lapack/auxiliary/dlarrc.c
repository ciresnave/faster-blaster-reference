#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                                   const double *e, const double *pivmin, int *isplit, int *m, int *tlmax, double *lam,
                                   int *iwork, int *info) {
    (void)e;
    (void)pivmin;

    *info = 0;
    *m = 0;
    *tlmax = 0;
    *isplit = (*n > 0) ? *n : 0;

    if (*jobt != 'T' && *jobt != 't' && *jobt != 'N' && *jobt != 'n') {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*vl > *vu) {
        *info = -4;
        return;
    }
    if (*n == 0) {
        return;
    }

    for (int i = 0; i < *n; ++i) {
        if (d[i] > *vl && d[i] <= *vu) {
            if (*m == 0) {
                *isplit = i + 1;
            }
            lam[*m] = d[i];
            iwork[*m] = i + 1;
            (*m)++;
        }
    }

    *tlmax = *m;
    if (*m == 0) {
        lam[0] = (*vl + *vu) * 0.5;
        iwork[0] = 0;
    }
}
