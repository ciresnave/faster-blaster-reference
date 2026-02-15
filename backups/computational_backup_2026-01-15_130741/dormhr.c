/* dormhr - Multiply by orthogonal matrix from Hessenberg reduction
/**
 * DORMHR - Apply orthogonal matrix from DGEHRD (Hessenberg reduction)
 *
 * Applies Q from the Hessenberg reduction:
 *   C := Q*C  or  C := C*Q**T  or  C := Q**T*C  or  C := C*Q
 *
 * Algorithm: Use DORMQR with appropriate index ranges.
 */

#include <math.h>
#include <string.h>

extern void dormqr_(const char *, const char *, const int *, const int *,
                    const int *, const double *, const int *, const double *,
                    double *, const int *, double *, const int *, int *);

LAPACK_KERNEL void dormhr_(const char *side, const char *trans, const int *m, const int *n,
             const int *ilo, const int *ihi, const double *a, const int *lda,
             const double *tau, double *c, const int *ldc, double *work,
             const int *lwork, int *info) {
  *info = 0;
  int mm = *m;
  int nn = *n;
  int ilov = *ilo;
  int ihiv = *ihi;
  int ldav = *lda;
  int ldcv = *ldc;
  int lworkv = *lwork;

  int left = (side[0] == 'L' || side[0] == 'l');
  int nq = left ? mm : nn;
  int nh = ihiv - ilov;

  /* Validate input */
  if (mm < 0) {
    *info = -3;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ilov < 1 || ilov > (nq > 1 ? nq : 1)) {
    *info = -5;
    return;
  }
  if (ihiv < (ilov - 1 > 0 ? ilov - 1 : 0) || ihiv > nq) {
    *info = -6;
    return;
  }
  if (ldav < (nq > 1 ? nq : 1)) {
    *info = -8;
    return;
  }
  if (ldcv < (mm > 1 ? mm : 1)) {
    *info = -11;
    return;
  }

  /* Workspace query */
  if (lworkv == -1) {
    work[0] = (double)(left ? nn : mm) * nh;
    return;
  }

  /* Quick return */
  if (mm == 0 || nn == 0 || nh == 0)
    return;

  if (left) {
    int mi = ihiv - ilov;
    int ic = ilov - 1;
    dormqr_(side, trans, &mi, n, &nh, &a[ilov + ilov * ldav], lda, tau,
            &c[ilov], ldc, work, lwork, info);
  } else {
    int ni = ihiv - ilov;
    int jc = ilov - 1;
    dormqr_(side, trans, m, &ni, &nh, &a[ilov + ilov * ldav], lda, tau,
            &c[jc * ldcv], ldc, work, lwork, info);
  }
}

