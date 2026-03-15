/* ddetnrm - Normalize determinant to base and exponent form */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>


LAPACK_AUX FBR_EXPORT void ddetnrm_(double *det, double *base, int *exp) {
  if (*det == 0.0) {
    *base = 1.0;
    *exp = 0;
    return;
  }

  double absdet = fabs(*det);
  int sign = (*det > 0.0) ? 1 : -1;

  // Normalize to form: det = sign * base * 2^exp where 1 <= base < 2
  int exponent = (int)floor(log2(absdet));
  double mantissa = absdet / pow(2.0, (double)exponent);

  *base = sign * mantissa;
  *exp = exponent;
}
