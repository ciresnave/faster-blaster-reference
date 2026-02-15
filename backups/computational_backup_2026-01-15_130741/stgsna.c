/**
 * STGSNA - Estimate reciprocal condition numbers
 *
 * PURPOSE:
 * Estimates reciprocal condition numbers for eigenvalues/eigenvectors.
 *
 * NOTE: Simplified implementation - sets condition numbers to 1
 */
#include <math.h>

LAPACK_KERNEL void stgsna_(const int *job, const int *howmny, const int *select, const int *n,
             const float *a, const int *lda, const float *b, const int *ldb,
             const float *vl, const int *ldvl, const float *vr, const int *ldvr,
             float *s, float *dif, const int *mm, int *m, float *work,
             const int *lwork, int *iwork, int *info) {
  (void)job;
  (void)howmny;
  (void)select;
  (void)a;
  (void)b;
  (void)vl;
  (void)vr;
  (void)work;
  (void)iwork;
  int nn = *n, ldav = *lda, ldbv = *ldb, ldvlv = *ldvl, ldvrv = *ldvr,
      mmv = *mm, lworkv = *lwork;
  int i;

  *info = 0;
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ldav < (nn > 1 ? nn : 1)) {
    *info = -6;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }
  if (ldvlv < 1) {
    *info = -10;
    return;
  }
  if (ldvrv < 1) {
    *info = -12;
    return;
  }
  if (mmv < nn) {
    *info = -15;
    return;
  }
  if (lworkv < 1 && lworkv != -1) {
    *info = -18;
    return;
  }

  if (lworkv == -1) {
    work[0] = (float)(nn > 1 ? nn : 1);
    return;
  }

  *m = nn;
  for (i = 0; i < nn; i++) {
    if (s)
      s[i] = 1.0f;
    if (dif)
      dif[i] = 1.0f;
  }
}

