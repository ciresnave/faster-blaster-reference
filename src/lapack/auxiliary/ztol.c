/**
 * @file ztol.c
 * @brief ZTOL - Complex tolerance (double)
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void ztol_(double *a_re, double *a_im, double *eps, double *tol) {
  if (!a_re || !a_im || !eps || !tol)
    return;

  double mag = sqrt((*a_re) * (*a_re) + (*a_im) * (*a_im));
  *tol = mag * (*eps);
}


