#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
/* zberb - Complex BLAS error bound (backward)  *   * Purpose:  * Returns the
 * backward error bound for double_complex BLAS operations  * This is the
 * machine epsilon (DBL_EPSILON) for double precision  *   * Parameters:  * berr
 * - Output: backward error bound  *   * Returns:  *   Machine epsilon
 * = 2.220446049250313e-16  *   * Note:  * This value represents the relative
 * machine precision for double precision  * floating point operations and is
 * used in error analysis for complex BLAS.  */
LAPACK_AUX void zberb_(double *berr) {
  const double eps = 2.220446049250313e-16;
  if (!berr)
    return;
  *berr = eps;
}

