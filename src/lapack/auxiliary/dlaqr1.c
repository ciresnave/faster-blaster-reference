#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqr1_(int *n, double *h, int *ldh, double *sr, double *si, double *cr, double *ci) {
    *cr = 1.0;
    *ci = 0.0;
}

/* dlaqr1: no-underscore C alias for Fortran-convention dlaqr1_ */
FBR_EXPORT void dlaqr1(int *n, double *h, int *ldh, double *sr, double *si, double *cr, double *ci) {
    dlaqr1_(n, h, ldh, sr, si, cr, ci);
}
