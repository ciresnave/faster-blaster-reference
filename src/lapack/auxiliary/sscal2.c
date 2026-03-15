/**
 * @file sscal2.c
 * @brief SSCAL2 - Scale vector (LAPACK variant)
 * x := alpha * x
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sscal2_(int *n, float *alpha, float *x, int *incx) {
  if (!alpha || !x)
    return;
  if (*n <= 0 || *incx <= 0)
    return;

  float a = *alpha;

  for (int i = 0; i < *n; i++) {
    x[i * (*incx)] *= a;
  }
}



