/**
 * DTGSNA - Estimate reciprocal condition numbers
 *
 * PURPOSE:
 * Estimates reciprocal condition numbers for specified eigenvalues
 * and/or eigenvectors of a matrix pair (A, B).
 *
 * NOTE: Simplified implementation - sets condition numbers to 1
 */
#include <math.h>

LAPACK_KERNEL void dtgsna_(const int *job, const int *howmny, const int *select, const int *n,
             const double *a, const int *lda, const double *b, const int *ldb,
             const double *vl, const int *ldvl, const double *vr,
             const int *ldvr, double *s, double *dif, const int *mm, int *m,
             double *work, const int *lwork, int *iwork, int *info) {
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
    work[0] = (double)(nn > 1 ? nn : 1);
    return;
  }

  *m = nn;
  for (i = 0; i < nn; i++) {
    if (s)
      s[i] = 1.0;
    if (dif)
      dif[i] = 1.0;
  }
}

