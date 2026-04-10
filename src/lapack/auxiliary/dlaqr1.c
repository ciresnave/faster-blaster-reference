#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqr1_(int *n, double *h, int *ldh, double *sr, double *si, double *cr, double *ci) {
    *cr = 1.0;
    *ci = 0.0;
}

