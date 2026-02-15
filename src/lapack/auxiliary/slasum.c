/**
 * @file slasum.c
 * @brief SLASUM - Sum absolute values of vector elements
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX float slasum_(const int *n, const float *x, const int *incx) {
  if (*n <= 0 || *incx <= 0)
    return 0.0f;

  float sum = 0.0f;
  int ix = 0;

  for (int i = 0; i < *n; i++) {
    sum += fabsf(x[ix]);
    ix += *incx;
  }

  return sum;
}


