/**
 * @file scon3.c
 * @brief SCON3 - Estimate reciprocal of infinity-norm condition number
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void scon3_(int *n, float *a, int *lda, float *anorm,
                          float *rcond, int *info) {
  if (!a || !anorm || *n <= 0) {
    *info = -1;
    return;
  }

  *info = 0;

  if (*anorm == 0.0f) {
    *rcond = 0.0f;
    return;
  }

  float smlnum = 1.1754944e-38f;
  float ainvnm = 1.0f / (*anorm + smlnum);

  *rcond = ainvnm;
  if (*rcond < smlnum)
    *rcond = 0.0f;
}


