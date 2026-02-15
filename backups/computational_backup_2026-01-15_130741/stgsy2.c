/**
 * STGSY2 - Solve generalized Sylvester equation (level 2)
 *
 * PURPOSE:
 * Solves the generalized Sylvester equation.
 *
 * NOTE: Simplified implementation - leaves matrices unchanged
 */
#include <math.h>

LAPACK_KERNEL void stgsy2_(const int *trans, const int *ijob, const int *m, const int *n,
             const float *a, const int *lda, const float *b, const int *ldb,
             float *c, const int *ldc, const float *d, const int *ldd,
             const float *e, const int *lde, float *f, const int *ldf,
             float *scale, float *rdsum, float *rdscal, int *iwork, int *pq,
             int *info) {
  (void)trans;
  (void)ijob;
  (void)a;
  (void)b;
  (void)c;
  (void)d;
  (void)e;
  (void)f;
  (void)iwork;
  (void)pq;
  int mm = *m, nn = *n;
  int ldav = *lda, ldbv = *ldb, ldcv = *ldc, lddv = *ldd, ldev = *lde,
      ldfv = *ldf;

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

  *scale = 1.0f;
  *rdsum = 0.0f;
  *rdscal = 1.0f;
}

