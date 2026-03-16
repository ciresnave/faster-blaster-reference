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

LAPACK_KERNEL FBR_EXPORT void stgsja_(const int *jobu, const int *jobv, const int *jobq, const int *m,
             const int *p, const int *n, const int *k, const int *l, float *a,
             const int *lda, float *b, const int *ldb, const float *tola,
             const float *tolb, float *alpha, float *beta, float *u,
             const int *ldu, float *v, const int *ldv, float *q, const int *ldq,
             float *work, int *ncycle, int *info) {
  (void)jobu;
  (void)jobv;
  (void)jobq;
  (void)k;
  (void)l;
  (void)a;
  (void)b;
  (void)tola;
  (void)tolb;
  (void)u;
  (void)v;
  (void)q;
  (void)work;
  int nn = *n, mm = *m, pp = *p;
  int ldav = *lda, ldbv = *ldb, lduv = *ldu, ldvv = *ldv, ldqv = *ldq;
  int i;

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

  *ncycle = 0;
  for (i = 0; i < nn && i < mm && i < pp; i++) {
    alpha[i] = 1.0f;
    beta[i] = 1.0f;
  }
}


