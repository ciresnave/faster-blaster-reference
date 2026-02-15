/**
 * SORMHR - Multiply by orthogonal matrix from SGEHRD (Hessenberg reduction)
 *
 * Applies the orthogonal matrix Q (or Q**T) from the Hessenberg reduction
 * SGEHRD to a general matrix C:
 *   C := Q*C  or  C := Q**T*C
 *
 * Algorithm: Apply stored Householder reflectors using SORMQR.
 */

#include <math.h>
#include <string.h>

extern void sormqr_(const char *, const char *, const int *, const int *,
                    const int *, const float *, const int *, const float *,
                    float *, const int *, float *, const int *, int *);

LAPACK_KERNEL void sormhr_(const char *side, const char *trans, const int *m, const int *n,
             const int *ilo, const int *ihi, const float *a, const int *lda,
             const float *tau, float *c, const int *ldc, float *work,
             const int *lwork, int *info) {
  *info = 0;
  int mm = *m;
  int nn = *n;
  int ilov = *ilo;
  int ihiv = *ihi;
  int ldav = *lda;
  int ldcv = *ldc;
  int lworkv = *lwork;

  /* Validate input */
  int left = (side[0] == 'L' || side[0] == 'l');
  int notran = (trans[0] == 'N' || trans[0] == 'n');
  int nq = left ? mm : nn;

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

  /* Quick return or workspace query */
  if (lworkv == -1) {
    work[0] = (float)(mm * nn);
    return;
  }

  if (mm == 0 || nn == 0 || ilov == ihiv) {
    return;
  }

  /* Apply the Householder reflectors */
  int nh = ihiv - ilov + 1; /* Number of Householder reflectors */
  int mi = left ? nh : mm;
  int ni = left ? nn : nh;

  /* Adjust pointers to skip rows/columns outside [ILO,IHI] */
  const float *a_sub =
      left ? &a[(ilov - 1) + (ilov - 1) * ldav] : &a[(ilov - 1) * ldav];
  float *c_sub = left ? &c[(ilov - 1)] : &c[(ilov - 1) * ldcv];

  /* Call SORMQR to apply the reflectors */
  sormqr_(side, trans, &mi, &ni, &nh, a_sub, lda, &tau[ilov - 1], c_sub, ldc,
          work, lwork, info);
}

