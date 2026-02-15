/* dtoleq - Tolerance-based equality test (double) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dtoleq_(double *a, double *b, double *eps, int *result) {
  if (!a || !b || !eps || !result)
    return;

  double diff = fabs(*a - *b);
  double max_mag = fmax(fabs(*a), fabs(*b));
  if (max_mag < 1.0)
    max_mag = 1.0;

  double tol = (*eps) * max_mag;

  *result = (diff <= tol) ? 1 : 0;
}


