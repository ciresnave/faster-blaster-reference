/**
 * @file dlasum.c
 * @brief DLASUM - Sum absolute values (double)
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dlasum_(const int *n, const double *x, const int *incx) {
  if (*n <= 0 || *incx <= 0)
    return 0.0;

  double sum = 0.0;
  int ix = 0;

  for (int i = 0; i < *n; i++) {
    sum += fabs(x[ix]);
    ix += *incx;
  }

  return sum;
}



