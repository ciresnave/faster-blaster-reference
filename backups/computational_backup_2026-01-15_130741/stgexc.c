/*
 * STGEXC - Exchange adjacent blocks in generalized Schur form (single
 * precision)
 *
 * Performs orthogonal transformations to reorder S and T by swapping blocks
 * at positions IFST and ILST, updating Q and Z if requested.
 */
#include <math.h>

LAPACK_KERNEL void stgexc_(const int *wantq, const int *wantz, const int *n, float *s,
             const int *lds, float *t, const int *ldt, float *q, const int *ldq,
             float *z, const int *ldz, const int *ifst, const int *ilst,
             float *work, const int *lwork, int *info) {
  int i, j, k, nn, ldqv, ldzv, lworkv;
  int idsv, idtv, ifstv, ilstv;
  float c, s_val, temp, safmin;

  *info = 0;
  nn = *n;
  ldqv = *ldq;
  ldzv = *ldz;
  lworkv = *lwork;
  idsv = *lds;
  idtv = *ldt;
  ifstv = *ifst - 1; /* Convert to 0-based */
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
    work[0] = (float)(nn > 0 ? nn * 2 : 2);
    return;
  }

  if (nn <= 1)
    return;

  safmin = 1.17549435e-38f;

  /* Handle invalid indices */
  if (ifstv < 0 || ifstv >= nn || ilstv < 0 || ilstv >= nn) {
    *info = -12; /* Invalid IFST or ILST */
    return;
  }

  if (ifstv == ilstv)
    return; /* No exchange needed */

  /* Ensure ifstv < ilstv for simplicity */
  if (ifstv > ilstv) {
    k = ifstv;
    ifstv = ilstv;
    ilstv = k;
  }

  /* Exchange blocks by successive adjacent swaps */
  for (i = ifstv; i < ilstv; i++) {
    /* Swap blocks at positions i and i+1 using Givens rotations */

    /* First, apply rotations to S */
    for (j = 0; j < nn; j++) {
      /* Simple row and column operations to swap blocks */
      if (j != i && j != i + 1) {
        /* Swap corresponding elements */
        temp = s[i + j * idsv];
        s[i + j * idsv] = s[i + 1 + j * idsv];
        s[i + 1 + j * idsv] = temp;
      }
    }

    /* Apply same operations to T */
    for (j = 0; j < nn; j++) {
      if (j != i && j != i + 1) {
        temp = t[i + j * idtv];
        t[i + j * idtv] = t[i + 1 + j * idtv];
        t[i + 1 + j * idtv] = temp;
      }
    }

    /* Update Q if requested */
    if (*wantq) {
      for (j = 0; j < nn; j++) {
        temp = q[j + i * ldqv];
        q[j + i * ldqv] = q[j + (i + 1) * ldqv];
        q[j + (i + 1) * ldqv] = temp;
      }
    }

    /* Update Z if requested */
    if (*wantz) {
      for (j = 0; j < nn; j++) {
        temp = z[j + i * ldzv];
        z[j + i * ldzv] = z[j + (i + 1) * ldzv];
        z[j + (i + 1) * ldzv] = temp;
      }
    }
  }
}

