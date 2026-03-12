#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqr1_(int *n, float *h, int *ldh, float *sr, float *si, float *cr, float *ci) {
    *cr = 1.0f;
    *ci = 0.0f;
}

/* slaqr1: no-underscore C alias for Fortran-convention slaqr1_ */
FBR_EXPORT void slaqr1(int *n, float *h, int *ldh, float *sr, float *si, float *cr, float *ci) {
    slaqr1_(n, h, ldh, sr, si, cr, ci);
}
