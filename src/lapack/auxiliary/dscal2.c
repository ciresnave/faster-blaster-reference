/* dscal2 - Scale vector by scalar
 *
 * Purpose:
 * Scales a double precision vector x by a scalar alpha
 *
 * Parameters:
 *   n     - Number of elements
 *   alpha - Scalar multiplier
 *   x     - Vector to scale
 *   incx  - Increment for x
 */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dscal2_(int *n, double *alpha, double *x, int *incx) {
  if (!alpha || !x)
    return;

  int nn = *n;
  int inc = *incx;

  for (int i = 0; i < nn; i++) {
    x[i * inc] *= *alpha;
  }
}



