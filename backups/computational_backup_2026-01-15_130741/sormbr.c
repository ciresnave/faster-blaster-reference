/**
 * SORMBR - Apply orthogonal matrix from SGEBRD (bidiagonal reduction)
 *
 * Applies Q or P**T from the bidiagonal reduction SGEBRD:
 *   C := Q*C, C := C*Q**T, C := P*C, or C := C*P**T
 *
 * Algorithm: Use SORMQR or SORMLQ depending on whether applying Q or P.
 */

#include <math.h>
#include <string.h>

extern void sormqr_(const char *, const char *, const int *, const int *,
                    const int *, const float *, const int *, const float *,
                    float *, const int *, float *, const int *, int *);
extern void sormlq_(const char *, const char *, const int *, const int *,
                    const int *, const float *, const int *, const float *,
                    float *, const int *, float *, const int *, int *);

LAPACK_KERNEL void sormbr_(const char *vect, const char *side, const char *trans,
             const int *m, const int *n, const int *k, const float *a,
             const int *lda, const float *tau, float *c, const int *ldc,
             float *work, const int *lwork, int *info) {
  *info = 0;
  int mm = *m;
  int nn = *n;
  int kk = *k;
  int ldav = *lda;
  int ldcv = *ldc;
  int lworkv = *lwork;

  int applyq = (vect[0] == 'Q' || vect[0] == 'q');
  int left = (side[0] == 'L' || side[0] == 'l');
  int notran = (trans[0] == 'N' || trans[0] == 'n');
  int nq = left ? mm : nn;
  int nw = left ? nn : mm;

  /* Validate input */
  if (mm < 0) {
    *info = -4;
    return;
  }
  if (nn < 0) {
    *info = -5;
    return;
  }
  if (kk < 0 || kk > nq) {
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
    work[0] = (float)(nw * (kk > 1 ? kk : 1));
    return;
  }

  /* Quick return */
  if (mm == 0 || nn == 0 || kk == 0)
    return;

  if (applyq) {
    /* Apply Q using SORMQR */
    if (left) {
      sormqr_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
    } else {
      sormqr_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
    }
  } else {
    /* Apply P using SORMLQ */
    sormlq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
  }
}

