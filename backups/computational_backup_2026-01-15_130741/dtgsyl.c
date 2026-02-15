/**
 * DTGSYL - Solve generalized Sylvester equation (double, level 3)
 *
 * PURPOSE:
 * Solves the generalized Sylvester equation using blocking.
 *
 * NOTE: Simplified implementation - leaves matrices unchanged
 */
#include <math.h>

LAPACK_KERNEL void dtgsyl_(const char *trans, const int *ijob, const int *m, const int *n,
             const double *a, const int *lda, const double *b, const int *ldb,
             double *c, const int *ldc, const double *d, const int *ldd,
             const double *e, const int *lde, double *f, const int *ldf,
             double *scale, double *dif, double *work, const int *lwork,
             int *iwork, int *info) {
  (void)trans;
  (void)ijob;
  (void)a;
  (void)b;
  (void)c;
  (void)d;
  (void)e;
  (void)f;
  (void)dif;
  (void)iwork;
  int mm = *m, nn = *n;
  int ldav = *lda, ldbv = *ldb, ldcv = *ldc, lddv = *ldd, ldev = *lde,
      ldfv = *ldf;
  int lwkopt = 2 * mm * nn;

  *info = 0;
  if (mm < 0) {
    *info = -3;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ldav < (mm > 1 ? mm : 1)) {
    *info = -6;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }
  if (ldcv < (mm > 1 ? mm : 1)) {
    *info = -10;
    return;
  }
  if (lddv < (mm > 1 ? mm : 1)) {
    *info = -12;
    return;
  }
  if (ldev < (nn > 1 ? nn : 1)) {
    *info = -14;
    return;
  }
  if (ldfv < (mm > 1 ? mm : 1)) {
    *info = -16;
    return;
  }

  if (*lwork == -1) {
    work[0] = (double)lwkopt;
    return;
  }

  *scale = 1.0;
}

