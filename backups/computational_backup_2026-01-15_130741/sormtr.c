/**
 * SORMTR - Apply orthogonal matrix from SSYTRD (tridiagonal reduction)
 *
 * Applies Q from the symmetric tridiagonal reduction SSYTRD:
 *   C := Q*C  or  C := C*Q**T  or  C := Q**T*C  or  C := C*Q
 *
 * Algorithm: Use SORMQL depending on storage (upper/lower).
 */

#include <math.h>
#include <string.h>

extern void sormql_(const char *, const char *, const int *, const int *,
                    const int *, const float *, const int *, const float *,
                    float *, const int *, float *, const int *, int *);
extern void sormqr_(const char *, const char *, const int *, const int *,
                    const int *, const float *, const int *, const float *,
                    float *, const int *, float *, const int *, int *);

LAPACK_KERNEL void sormtr_(const char *side, const char *uplo, const char *trans,
             const int *m, const int *n, const float *a, const int *lda,
             const float *tau, float *c, const int *ldc, float *work,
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
    work[0] = (float)(left ? nn : mm) * (nq - 1);
    return;
  }

  /* Quick return */
  if (mm == 0 || nn == 0 || nq == 1)
    return;

  int nqm1 = nq - 1;

  if (upper) {
    /* Q stored in upper triangle, use SORMQL */
    sormql_(side, trans, m, n, &nqm1, a, lda, tau, c, ldc, work, lwork, info);
  } else {
    /* Q stored in lower triangle, use SORMQR */
    if (left) {
      int m1 = mm - 1;
      sormqr_(side, trans, &m1, n, &nqm1, &a[1], lda, tau, &c[1], ldc, work,
              lwork, info);
    } else {
      int n1 = nn - 1;
      sormqr_(side, trans, m, &n1, &nqm1, &a[1], lda, tau, &c[ldcv], ldc, work,
              lwork, info);
    }
  }
}

