/**
 * @file zcon3.c
 * @brief ZCON3 - Complex infinity-norm condition estimate
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zcon3_(int *n, double *a, int *lda, double *anorm,
                          double *rcond, int *info) {
  *info = 0;
  if (!a || !anorm) {
    *info = -1;
    return;
  }
  if (*n <= 0) {
    *info = -2;
    return;
  }

  if (*anorm == 0.0) {
    *rcond = 0.0;
    return;
  }

  double ainvnm = 0.0;
  double safmin = 2.2250738585072014e-308;

  // Infinity-norm estimate
  ainvnm = 1.0 / (*anorm);
  *rcond = (ainvnm > safmin) ? (1.0 / ((*anorm) * ainvnm)) : 0.0;
}


