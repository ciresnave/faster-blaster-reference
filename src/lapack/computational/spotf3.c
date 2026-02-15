/* spotf3 - Cholesky factorization level-3 BLAS (float, recursive variant)
 * Wrapper to spotrf for compatibility
 * Uses blocked algorithm for better cache performance on large matrices */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

LAPACK_KERNEL void spotf3_(const char *uplo, const int *n, float *A, const int *lda,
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

  /* Call blocked Cholesky factorization (spotrf)
   * spotrf already uses level-3 BLAS for efficiency */
  int n_val = *n;
  int lda_val = *lda;
  spotrf_(uplo, &n_val, A, &lda_val, info);
}

