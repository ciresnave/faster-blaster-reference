#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaev2_(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1) {
    float sm = *a + *c;
    float df = *a - *c;
    float adf = fabsf(df);
    float tb = *b + *b;
    float ab = fabsf(tb);
    float rt = sqrtf(df * df + tb * tb);

    if (sm < 0.0f) {
        *rt1 = 0.5f * (sm - rt);
        *rt2 = (*a / *rt1) * (*c) - (*b / *rt1) * (*b);
    } else if (sm > 0.0f) {
        *rt1 = 0.5f * (sm + rt);
        *rt2 = (*a / *rt1) * (*c) - (*b / *rt1) * (*b);
    } else {
        *rt1 = 0.5f * rt;
        *rt2 = -0.5f * rt;
    }

    if (df >= 0.0f) {
        *cs1 = df + rt;
        *sn1 = tb;
    } else {
        *cs1 = tb;
        *sn1 = -df + rt;
    }
}

/* slaev2: no-underscore C alias for Fortran-convention slaev2_ */
FBR_EXPORT void slaev2(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1) {
    slaev2_(a, b, c, rt1, rt2, cs1, sn1);
}
