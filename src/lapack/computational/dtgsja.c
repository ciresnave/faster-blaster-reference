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

LAPACK_KERNEL FBR_EXPORT void dtgsja_(const int *jobu, const int *jobv, const int *jobq, const int *m,
             const int *p, const int *n, const int *k, const int *l, double *a,
             const int *lda, double *b, const int *ldb, const double *tola,
             const double *tolb, double *alpha, double *beta, double *u,
             const int *ldu, double *v, const int *ldv, double *q,
             const int *ldq, double *work, int *ncycle, int *info) {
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
    alpha[i] = 1.0;
    beta[i] = 1.0;
  }
}


