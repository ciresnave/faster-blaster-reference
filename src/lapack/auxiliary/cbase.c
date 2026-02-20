/* cbase - Return machine base (radix) for floating point arithmetic */
#include <float.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX float cbase_(void) {
  // Return the radix of floating-point representation
  // For IEEE 754 binary floating point, this is 2
  return (float)FLT_RADIX;
}


