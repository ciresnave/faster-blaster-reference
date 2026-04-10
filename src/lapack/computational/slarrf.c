/* slarrf - Newton refinement of eigenvalues */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w,
                                      float *wgap, float *werr, float *spdiam, float *clgap, float *pivmin,
                                      float *sigma, float *dplus, float *lplus, float *work, int *info) {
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

    *pivmin = fabsf(ld[0]);
    for (int i = 1; i < nn; i++) {
        float current = fabsf(ld[i]);
        if (current < *pivmin) {
            *pivmin = current;
        }
    }
    if (wgap) {
        wgap[*clstrt - 1] = (*clgap > 0.0F) ? *clgap : *spdiam;
    }
    if (werr) {
        werr[*clstrt - 1] = *pivmin;
    }
    if (work) {
        work[0] = *sigma;
    }
}
