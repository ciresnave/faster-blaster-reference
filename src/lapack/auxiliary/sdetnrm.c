/* sdetnrm - Determinant normalization */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sdetnrm_(float *det, float *base, int *exp) {
    if (*det == 0.0F) {
        *base = 1.0F;
        *exp = 0;
        return;
    }

    float absdet = fabsf(*det);
    int sign = (*det > 0.0F) ? 1 : -1;
    int exponent = (int)floorf(log2f(absdet));
    float mantissa = absdet / powf(2.0F, (float)exponent);

    *base = ((float)sign) * mantissa;
    *exp = exponent;
}
