/* stol - Compute relative tolerance */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void stol_(float *a, float *eps, float *tol) {
  if (!a || !eps || !tol)
    return;

  // Tolerance = |a| * eps (relative error)
  *tol = fabsf(*a) * (*eps);

  // Ensure minimum tolerance
  if (*tol < *eps)
    *tol = *eps;
}


