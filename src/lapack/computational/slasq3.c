#include <blas_reference.h>
/* QR singular values 3 */
FBR_EXPORT void slasq3_(int *i0, int *n0, float *z, int *pp, float *dmin, float *sigma, float *desig, float *qmax,
                        int *nfail, int *iter, int *ndiv, int *ieee, int *ttype, float *dmin1, float *dmin2, float *dn,
                        float *dn1, float *dn2, float *g, float *tau) {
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
