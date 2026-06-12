#include <blas_reference.h>
#include <math.h>
LAPACK_AUX FBR_EXPORT void slasy2_(float *a, float *b, float *c, float *rt1, float *rt2) {
    float half_trace = (*a + *c) * 0.5f;
    float d = (*a - *c) * 0.5f;
    float disc = sqrtf((d * d) + ((*b) * (*b)));
    *rt1 = half_trace + disc;
    *rt2 = half_trace - disc;
}

