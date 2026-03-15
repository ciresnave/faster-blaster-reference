/**
 * @file zgrow.c
 * @brief ZGROW - Compute row growth factor
 * Measures stability of factorization via growth factor
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zgrow_(int *n, double *a, int *lda, double *anorm,
                          double *unorm, double *growth, int *info) {
  *info = 0;
  if (!a || !anorm || !unorm || !growth) {
    *info = -1;
    return;
  }

  // Growth factor = ||U|| / ||A||
  if (*anorm > 0.0) {
    *growth = (*unorm) / (*anorm);
  } else {
    *growth = 0.0;
  }
}



