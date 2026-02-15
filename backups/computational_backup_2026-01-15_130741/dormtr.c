/* dormtr - Multiply by orthogonal matrix from tridiagonal reduction
/**
 * DORMTR - Apply orthogonal matrix from DSYTRD (tridiagonal reduction)
 *
 * Applies Q from the symmetric tridiagonal reduction DSYTRD:
 *   C := Q*C  or  C := C*Q**T  or  C := Q**T*C  or  C := C*Q
 *
 * Algorithm: Use DORMQL or DORMQR depending on storage.
 */

#include <math.h>
#include <string.h>

extern void dormql_(const char *, const char *, const int *, const int *,
                    const int *, const double *, const int *, const double *,
                    double *, const int *, double *, const int *, int *);
extern void dormqr_(const char *, const char *, const int *, const int *,
                    const int *, const double *, const int *, const double *,
                    double *, const int *, double *, const int *, int *);

LAPACK_KERNEL void dormtr_(const char *side, const char *uplo, const char *trans,
             const int *m, const int *n, const double *a, const int *lda,
             const double *tau, double *c, const int *ldc, double *work,
             const int *lwork, int *info) {
  *info = 0;
  int mm = *m;
  int nn = *n;
  int ldav = *lda;
  int ldcv = *ldc;
  int lworkv = *lwork;

  int left = (side[0] == 'L' || side[0] == 'l');
  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  int nq = left ? mm : nn;

  /* Validate input */
  if (mm < 0) {
    *info = -3;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ldav < (nq > 1 ? nq : 1)) {
    *info = -7;
    return;
  }
  if (ldcv < (mm > 1 ? mm : 1)) {
    *info = -10;
    return;
  }

  /* Workspace query */
  if (lworkv == -1) {
    work[0] = (double)(left ? nn : mm) * (nq - 1);
    return;
  }

  /* Quick return */
  if (mm == 0 || nn == 0 || nq == 1)
    return;

  int nqm1 = nq - 1;

  if (upper) {
    /* Q stored in upper triangle, use DORMQL */
    dormql_(side, trans, m, n, &nqm1, a, lda, tau, c, ldc, work, lwork, info);
  } else {
    /* Q stored in lower triangle, use DORMQR */
    if (left) {
      int m1 = mm - 1;
      dormqr_(side, trans, &m1, n, &nqm1, &a[1], lda, tau, &c[1], ldc, work,
              lwork, info);
    } else {
      int n1 = nn - 1;
      dormqr_(side, trans, m, &n1, &nqm1, &a[1], lda, tau, &c[ldcv], ldc, work,
              lwork, info);
    }
  }
}

