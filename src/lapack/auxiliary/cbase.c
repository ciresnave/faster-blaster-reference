/* cbase - Return machine base (radix) for floating point arithmetic */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float cbase_(void) {
  // Return the radix of floating-point representation
  // For IEEE 754 binary floating point, this is 2
  return (float)FLT_RADIX;
}



