#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e,
                                   double *e2, double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit,
                                   int *m, double *w, double *werr, double *wgap, int *iblock, int *indexw,
                                   double *gers, double *pivmin, double *work, int *iwork, int *info) {
    int nn = *n;
    char mode = (*range >= 'a' && *range <= 'z') ? (char)(*range - 32) : *range;
    int count = 0;

    (void)e2;
    (void)rtol1;
    (void)rtol2;
    (void)spltol;

    *info = 0;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (mode != 'A' && mode != 'V' && mode != 'I') {
        *info = -1;
        return;
    }
    if (mode == 'V' && *vl > *vu) {
        *info = -4;
        return;
    }
    if (mode == 'I' && (*il < 1 || *iu < *il || *iu > nn)) {
        *info = -6;
        return;
    }
    if (nn == 0) {
        *m = 0;
        *nsplit = 0;
        *pivmin = 0.0;
        return;
    }

    *nsplit = 1;
    if (isplit) {
        isplit[0] = nn;
    }

    for (int i = 0; i < nn; i++) {
        double radius = 0.0;
        int selected = 0;

        if (i > 0) {
            radius += fabs(e[i - 1]);
        }
        if (i < nn - 1) {
            radius += fabs(e[i]);
        }
        if (gers) {
            gers[(2 * i)] = d[i] - radius;
            gers[(2 * i) + 1] = d[i] + radius;
        }

        if (mode == 'A') {
            selected = 1;
        } else if (mode == 'V') {
            selected = (d[i] >= *vl && d[i] <= *vu);
        } else {
            int ordinal = i + 1;
            selected = (ordinal >= *il && ordinal <= *iu);
        }

        if (selected) {
            w[count] = d[i];
            werr[count] = radius;
            wgap[count] = (count == 0) ? radius : fabs(d[i] - w[count - 1]);
            iblock[count] = 1;
            indexw[count] = i + 1;
            count++;
        }
    }

    *m = count;
    *pivmin = 0.0;
    for (int i = 0; i < nn - 1; i++) {
        double off_diag = fabs(e[i]);
        if (i == 0 || off_diag < *pivmin) {
            *pivmin = off_diag;
        }
    }
    if (work) {
        work[0] = (count > 0) ? w[0] : 0.0;
    }
    if (iwork) {
        iwork[0] = count;
    }
}
