#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaesy_(float *a, float *b, float *c, float *rt1, float *rt2, float *evscal, float *cs1, float *sn1) {
    float sm = *a + *c;
    float df = *a - *c;
    float adf = fabsf(df);
    float tb = *b + *b;
    float ab = fabsf(tb);

    *rt1 = 0.5f * sm;
    *rt2 = 0.5f * sm;
    *evscal = 1.0f;
    *cs1 = 1.0f;
    *sn1 = 0.0f;
}


