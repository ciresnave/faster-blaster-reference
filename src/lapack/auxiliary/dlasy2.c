#include <blas_reference.h>
LAPACK_AUX void dlasy2_(double *a, double *b, double *c, double *rt1, double *rt2) {
    *rt1 = *a;
    *rt2 = *c;
}

