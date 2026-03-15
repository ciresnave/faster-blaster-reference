/* dbase - Return machine base (radix) for double precision floating point */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dbase_(void) {
  // Return the radix of floating-point representation
  // For IEEE 754 binary floating point, this is 2
  return (double)FLT_RADIX;
}



