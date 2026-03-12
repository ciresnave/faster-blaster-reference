#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2,
                        float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g) {
    *tau = 0.0f;
}

/* slasq4: no-underscore C alias for Fortran-convention slasq4_ */
FBR_EXPORT void slasq4(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2,
                        float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g) {
    slasq4_(i0, n0, z, pp, n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, ttype, g);
}
