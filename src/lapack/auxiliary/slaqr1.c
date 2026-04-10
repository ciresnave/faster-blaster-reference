#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqr1_(int *n, float *h, int *ldh, float *sr, float *si, float *cr, float *ci) {
    *cr = 1.0f;
    *ci = 0.0f;
}

