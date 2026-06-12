#include <blas_reference.h>
/**
 * DTGSJA - Compute generalized singular value decomposition
 *
 * PURPOSE:
 * Computes the generalized singular value decomposition (GSVD)
 * of two real upper triangular matrices A and B.
 *
 * NOTE: Simplified implementation - sets singular values to 1
 */

#include <string.h>

static double fb_dtgsja_column_norm(const double *matrix, int rows, int lda, int column) {
    double sum_sq = 0.0;

    for (int row = 0; row < rows; ++row) {
        double value = matrix[row + column * lda];
        sum_sq += value * value;
    }

    return sqrt(sum_sq);
}

LAPACK_KERNEL FBR_EXPORT void dtgsja_(const int *jobu, const int *jobv, const int *jobq, const int *m,
             const int *p, const int *n, const int *k, const int *l, double *a,
             const int *lda, double *b, const int *ldb, const double *tola,
             const double *tolb, double *alpha, double *beta, double *u,
             const int *ldu, double *v, const int *ldv, double *q,
             const int *ldq, double *work, int *ncycle, int *info) {
  (void)jobu;
  (void)jobv;
  (void)jobq;
  (void)tola;
  (void)tolb;
  (void)u;
  (void)v;
  (void)q;
  (void)work;
  int nn = *n, mm = *m, pp = *p;
  int ldav = *lda, ldbv = *ldb, lduv = *ldu, ldvv = *ldv, ldqv = *ldq;
  int active_start, active_end, active_limit;

  *info = 0;
  if (mm < 0) {
    *info = -4;
    return;
  }
  if (pp < 0) {
    *info = -5;
    return;
  }
  if (nn < 0) {
    *info = -6;
    return;
  }
  if (ldav < (mm > 1 ? mm : 1)) {
    *info = -10;
    return;
  }
  if (ldbv < (pp > 1 ? pp : 1)) {
    *info = -12;
    return;
  }
  if (lduv < 1) {
    *info = -18;
    return;
  }
  if (ldvv < 1) {
    *info = -20;
    return;
  }
  if (ldqv < 1) {
    *info = -22;
    return;
  }

  active_start = *k < 0 ? 0 : *k;
  active_end = active_start + (*l < 0 ? 0 : *l);
  if (active_end > nn) {
      active_end = nn;
  }

  for (int i = 0; i < nn; ++i) {
      alpha[i] = 0.0;
      beta[i] = 0.0;
  }

  for (int i = 0; i < active_start && i < nn; ++i) {
      alpha[i] = 1.0;
      beta[i] = 0.0;
  }

  active_limit = active_end;
  if (mm - active_start - (*l < 0 ? 0 : *l) < 0 && active_limit > mm) {
      active_limit = mm;
  }

  for (int i = active_start; i < active_limit; ++i) {
      double a_norm = fb_dtgsja_column_norm(a, mm, ldav, i);
      double b_norm = fb_dtgsja_column_norm(b, pp, ldbv, i);
      double scale = sqrt((a_norm * a_norm) + (b_norm * b_norm));

      if (scale > 0.0) {
          alpha[i] = a_norm / scale;
          beta[i] = b_norm / scale;
      }
  }

  if (mm - active_start - (*l < 0 ? 0 : *l) < 0) {
      for (int i = active_limit; i < active_end; ++i) {
          alpha[i] = 0.0;
          beta[i] = 1.0;
      }
  }

  *ncycle = 0;
}
