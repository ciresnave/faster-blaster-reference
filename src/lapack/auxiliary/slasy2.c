#include <blas_reference.h>
LAPACK_AUX void slasy2_(float *a, float *b, float *c, float *rt1, float *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}

