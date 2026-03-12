/* dtol - Compute relative tolerance (double) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dtol_(double *a, double *eps, double *tol) {
  if (!a || !eps || !tol)
    return;

  *tol = fabs(*a) * (*eps);

  if (*tol < *eps)
    *tol = *eps;
}



