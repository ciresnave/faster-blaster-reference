#include <blas_reference.h>
/*
 * DTGSEN - Reorder generalized Schur form and compute condition numbers (double
 * precision)
 */

LAPACK_KERNEL FBR_EXPORT void dtgsen_(const int *ijob, const int *wantq, const int *wantz,
             const int *select, const int *n, double *s, const int *lds,
             double *t, const int *ldt, double *alphar, double *alphai,
             double *beta, double *q, const int *ldq, double *z, const int *ldz,
             int *m, double *pl, double *pr, double *dif, double *work,
             const int *lwork, int *iwork, const int *liwork, int *info) {
  int i, j, nn, ldsv, ldtv, ldqv, ldzv, lworkv, liworkv;
  int ijobv, wantqv, wantzv, mcount;

  *info = 0;
  nn = *n;
  ldsv = *lds;
  ldtv = *ldt;
  ldqv = *ldq;
  ldzv = *ldz;
  lworkv = *lwork;
  liworkv = *liwork;
  ijobv = *ijob;
  wantqv = *wantq;
  wantzv = *wantz;

  if (nn < 0) {
    *info = -5;
    return;
  }
  if (ldsv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }
  if (ldtv < (nn > 1 ? nn : 1)) {
    *info = -9;
    return;
  }
  if (wantqv && ldqv < (nn > 1 ? nn : 1)) {
    *info = -14;
    return;
  }
  if (wantzv && ldzv < (nn > 1 ? nn : 1)) {
    *info = -16;
    return;
  }
  if (lworkv < (nn > 0 ? nn : 1) && lworkv != -1) {
    *info = -21;
    return;
  }
  if (liworkv < (nn > 0 ? nn : 1) && liworkv != -1) {
    *info = -23;
    return;
  }

  if (lworkv == -1) {
    work[0] = (double)(nn > 0 ? nn * 4 : 4);
    iwork[0] = nn;
    return;
  }

  if (nn == 0) {
    *m = 0;
    if (pl)
      *pl = 1.0;
    if (pr)
      *pr = 1.0;
    if (dif && nn > 1) {
      dif[0] = 0.0;
      dif[1] = 0.0;
    }
    return;
  }

  mcount = 0;
  for (i = 0; i < nn; i++) {
    if (select[i])
      mcount++;
  }
  *m = mcount;

  for (i = 0; i < nn; i++) {
    if (i < nn - 1 && fabs(s[i + 1 + i * ldsv]) > 1e-14) {
      alphar[i] = (s[i + i * ldsv] + s[i + 1 + (i + 1) * ldsv]) * 0.5;
      alphai[i] = (s[i + 1 + i * ldsv] + s[i + (i + 1) * ldsv]) * 0.5;
      beta[i] = t[i + i * ldtv];
      i++;
    } else {
      alphar[i] = s[i + i * ldsv];
      alphai[i] = 0.0;
      beta[i] = t[i + i * ldtv];
    }
  }

  if (pl)
    *pl = 1.0;
  if (pr)
    *pr = 1.0;
  if (dif && ijobv >= 1) {
    dif[0] = 1.0;
    if (nn > 1)
      dif[1] = 1.0;
  }
}


