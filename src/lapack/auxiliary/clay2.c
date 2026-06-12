#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clay2_(float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *rt1,
                       float _Complex *rt2) {
    float _Complex half_trace = (*a + *c) * 0.5F;
    float _Complex d = (*a - *c) * 0.5F;
    float _Complex disc = csqrtf((d * d) + ((*b) * (*b)));
    *rt1 = half_trace + disc;
    *rt2 = half_trace - disc;
}

