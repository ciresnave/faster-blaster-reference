/**
 * STBTRS - Solve triangular banded system of equations
 *
 * PURPOSE:
 * Solves a triangular system of the form A*X = B or A**T*X = B,
 * where A is a triangular band matrix of order N with KD super-diagonals or
 * sub-diagonals.
 */
#include <math.h>

extern void stbsv_(const char *uplo, const char *trans, const char *diag,
                   const int *n, const int *k, const float *a, const int *lda,
                   float *x, const int *incx);

LAPACK_KERNEL void stbtrs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *kd, const int *nrhs, const float *ab,
             const int *ldab, float *b, const int *ldb, int *info) {
  int nn = *n, kdv = *kd, nr = *nrhs;
  int ldabv = *ldab, ldbv = *ldb;
  int i, inc = 1;

  *info = 0;

  if (nn < 0) {
    *info = -4;
    return;
  }
  if (kdv < 0) {
    *info = -5;
    return;
  }
  if (nr < 0) {
    *info = -6;
    return;
  }
  if (ldabv < kdv + 1) {
    *info = -8;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -10;
    return;
  }

  if (nn == 0 || nr == 0)
    return;

  /* Solve A*X = B using BLAS STBSV for each column of B */
  for (i = 0; i < nr; i++) {
    stbsv_(uplo, trans, diag, n, kd, ab, ldab, &b[i * ldbv], &inc);
  }
}

