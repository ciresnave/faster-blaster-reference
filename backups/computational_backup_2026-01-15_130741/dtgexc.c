/*
 * DTGEXC - Exchange adjacent blocks in generalized Schur form (double
 * precision)
 */
#include <math.h>

LAPACK_KERNEL void dtgexc_(const int *wantq, const int *wantz, const int *n, double *s,
             const int *lds, double *t, const int *ldt, double *q,
             const int *ldq, double *z, const int *ldz, const int *ifst,
             const int *ilst, double *work, const int *lwork, int *info) {
  int i, j, k, nn, ldqv, ldzv, lworkv;
  int idsv, idtv, ifstv, ilstv;
  double temp;

  *info = 0;
  nn = *n;
  ldqv = *ldq;
  ldzv = *ldz;
  lworkv = *lwork;
  idsv = *lds;
  idtv = *ldt;
  ifstv = *ifst - 1;
  ilstv = *ilst - 1;

  if (nn < 0) {
    *info = -3;
    return;
  }
  if (idsv < (nn > 1 ? nn : 1)) {
    *info = -5;
    return;
  }
  if (idtv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }
  if (*wantq && ldqv < (nn > 1 ? nn : 1)) {
    *info = -9;
    return;
  }
  if (*wantz && ldzv < (nn > 1 ? nn : 1)) {
    *info = -11;
    return;
  }
  if (lworkv < (nn > 0 ? nn : 1) && lworkv != -1) {
    *info = -14;
    return;
  }

  if (lworkv == -1) {
    work[0] = (double)(nn > 0 ? nn * 2 : 2);
    return;
  }

  if (nn <= 1)
    return;
  if (ifstv < 0 || ifstv >= nn || ilstv < 0 || ilstv >= nn) {
    *info = -12;
    return;
  }
  if (ifstv == ilstv)
    return;

  if (ifstv > ilstv) {
    k = ifstv;
    ifstv = ilstv;
    ilstv = k;
  }

  for (i = ifstv; i < ilstv; i++) {
    for (j = 0; j < nn; j++) {
      if (j != i && j != i + 1) {
        temp = s[i + j * idsv];
        s[i + j * idsv] = s[i + 1 + j * idsv];
        s[i + 1 + j * idsv] = temp;
        temp = t[i + j * idtv];
        t[i + j * idtv] = t[i + 1 + j * idtv];
        t[i + 1 + j * idtv] = temp;
      }
    }
    if (*wantq)
      for (j = 0; j < nn; j++) {
        temp = q[j + i * ldqv];
        q[j + i * ldqv] = q[j + (i + 1) * ldqv];
        q[j + (i + 1) * ldqv] = temp;
      }
    if (*wantz)
      for (j = 0; j < nn; j++) {
        temp = z[j + i * ldzv];
        z[j + i * ldzv] = z[j + (i + 1) * ldzv];
        z[j + (i + 1) * ldzv] = temp;
      }
  }
}

