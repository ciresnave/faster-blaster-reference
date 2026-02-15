/* dtol - Compute relative tolerance (double) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dtol_(double *a, double *eps, double *tol) {
  if (!a || !eps || !tol)
    return;

  *tol = fabs(*a) * (*eps);

  if (*tol < *eps)
    *tol = *eps;
}


