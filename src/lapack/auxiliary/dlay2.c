#include <blas_reference.h>
#include <math.h>
LAPACK_AUX FBR_EXPORT void dlay2_(double *a, double *b, double *c, double *rt1, double *rt2) {
    double half_trace = (*a + *c) * 0.5;
    double d = (*a - *c) * 0.5;
    double disc = sqrt((d * d) + ((*b) * (*b)));
    *rt1 = half_trace + disc;
    *rt2 = half_trace - disc;
}

