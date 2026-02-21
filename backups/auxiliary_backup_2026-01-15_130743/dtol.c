/* dtol - Compute relative tolerance (double) */

LAPACK_AUX void dtol_(double *a, double *eps, double *tol) {
  if (!a || !eps || !tol)
    return;

  *tol = fabs(*a) * (*eps);

  if (*tol < *eps)
    *tol = *eps;
}



