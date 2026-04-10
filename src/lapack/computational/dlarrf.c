/* dlarrf - Newton refinement of eigenvalues */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w,
                                      double *wgap, double *werr, double *spdiam, double *clgap, double *pivmin,
                                      double *sigma, double *dplus, double *lplus, double *work, int *info) {
    int nn = *n;

    *info = 0;
    if (nn < 0) {
        *info = -1;
        return;
    }
    if (*clstrt < 1 || *clstrt > nn) {
        *info = -5;
        return;
    }
    if (*clend < *clstrt || *clend > nn) {
        *info = -6;
        return;
    }

    *sigma = w[*clstrt - 1];
    for (int i = 0; i < nn; i++) {
        dplus[i] = d[i];
        lplus[i] = l[i];
        if (i >= (*clstrt - 1) && i < *clend) {
            dplus[i] -= *sigma;
        }
    }

    *pivmin = fabs(ld[0]);
    for (int i = 1; i < nn; i++) {
        double current = fabs(ld[i]);
        if (current < *pivmin) {
            *pivmin = current;
        }
    }
    if (wgap) {
        wgap[*clstrt - 1] = (*clgap > 0.0) ? *clgap : *spdiam;
    }
    if (werr) {
        werr[*clstrt - 1] = *pivmin;
    }
    if (work) {
        work[0] = *sigma;
    }
}
