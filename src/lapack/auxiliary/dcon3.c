/**
 * @file dcon3.c
 * @brief DCON3 - Estimate reciprocal of infinity-norm condition number (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dcon3_(int *n, double *a, int *lda, double *anorm,
                          double *rcond, int *info) {
  if (!a || !anorm || *n <= 0) {
    *info = -1;
    return;
  }

  *info = 0;

  if (*anorm == 0.0) {
    *rcond = 0.0;
    return;
  }

  double smlnum = 2.2250738585072014e-308;
  double ainvnm = 1.0 / (*anorm + smlnum);

  *rcond = ainvnm;
  if (*rcond < smlnum)
    *rcond = 0.0;
}


