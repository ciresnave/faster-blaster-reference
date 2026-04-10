#include <blas_reference.h>
/* QR singular values 3 */
FBR_EXPORT void dlasq3_(int *i0, int *n0, double *z, int *pp, double *dmin, double *sigma, double *desig, double *qmax,
                        int *nfail, int *iter, int *ndiv, int *ieee, int *ttype, double *dmin1, double *dmin2,
                        double *dn, double *dn1, double *dn2, double *g, double *tau) {
    (void)pp;
    (void)ieee;

    if (*n0 < *i0) {
        *nfail += 1;
        return;
    }

    *iter += 1;
    *ndiv += (*n0 - *i0 + 1);
    *sigma += *tau;
    *desig = *sigma;
    *dmin = *dn;
    *dmin1 = *dn1;
    *dmin2 = *dn2;
    *g = *tau;
    *ttype = 1;
    if (z[0] > *qmax) {
        *qmax = z[0];
    }
}
