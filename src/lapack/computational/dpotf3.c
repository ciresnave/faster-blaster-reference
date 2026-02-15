/* dpotf3 - Cholesky factorization level-3 BLAS (double, recursive variant)
 * Wrapper to dpotrf for compatibility
 * Uses blocked algorithm for better cache performance on large matrices */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

LAPACK_KERNEL void dpotf3_(const char *uplo, const int *n, double *A, const int *lda,
             int *info) {
  *info = 0;

  /* Parameter validation */
  if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*lda < *n) {
    *info = -4;
    return;
  }

  if (*n == 0)
    return;

  /* Call blocked Cholesky factorization (dpotrf)
   * dpotrf already uses level-3 BLAS for efficiency */
  int n_val = *n;
  int lda_val = *lda;
  dpotrf_(uplo, &n_val, A, &lda_val, info);
}

