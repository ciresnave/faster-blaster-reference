#include <blas_reference.h>
/**
 * STGSJA - Compute generalized singular value decomposition
 *
 * PURPOSE:
 * Computes the generalized singular value decomposition (GSVD).
 *
 * NOTE: Simplified implementation - sets singular values to 1
 */

#include <string.h>

static float fb_stgsja_column_norm(const float *matrix, int rows, int lda, int column) {
    float sum_sq = 0.0F;

    for (int row = 0; row < rows; ++row) {
        float value = matrix[row + column * lda];
        sum_sq += value * value;
    }

    return sqrtf(sum_sq);
}

LAPACK_KERNEL FBR_EXPORT void stgsja_(const int *jobu, const int *jobv, const int *jobq, const int *m,
             const int *p, const int *n, const int *k, const int *l, float *a,
             const int *lda, float *b, const int *ldb, const float *tola,
             const float *tolb, float *alpha, float *beta, float *u,
             const int *ldu, float *v, const int *ldv, float *q, const int *ldq,
             float *work, int *ncycle, int *info) {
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
      alpha[i] = 0.0F;
      beta[i] = 0.0F;
  }

  for (int i = 0; i < active_start && i < nn; ++i) {
      alpha[i] = 1.0F;
      beta[i] = 0.0F;
  }

  active_limit = active_end;
  if (mm - active_start - (*l < 0 ? 0 : *l) < 0 && active_limit > mm) {
      active_limit = mm;
  }

  for (int i = active_start; i < active_limit; ++i) {
      float a_norm = fb_stgsja_column_norm(a, mm, ldav, i);
      float b_norm = fb_stgsja_column_norm(b, pp, ldbv, i);
      float scale = sqrtf((a_norm * a_norm) + (b_norm * b_norm));

      if (scale > 0.0F) {
          alpha[i] = a_norm / scale;
          beta[i] = b_norm / scale;
      }
  }

  if (mm - active_start - (*l < 0 ? 0 : *l) < 0) {
      for (int i = active_limit; i < active_end; ++i) {
          alpha[i] = 0.0F;
          beta[i] = 1.0F;
      }
  }

  *ncycle = 0;
}
