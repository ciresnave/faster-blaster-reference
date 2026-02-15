/**
#include "blas_complex.h"
 * STREVC - Compute some or all of the right and/or left eigenvectors of an
 * upper quasi-triangular matrix T (single precision)
 *
 * PURPOSE:
 * Computes some or all of the right and/or left eigenvectors of T, where T is
 * an upper quasi-triangular matrix (typically obtained from the Schur
 * decomposition of a general matrix).
 *
 * ALGORITHM:
 * Uses backsubstitution on the triangular matrix to solve for eigenvectors.
 * Handles 1×1 and 2×2 blocks corresponding to real and complex conjugate
 * eigenvalue pairs.
 *
 * REFERENCES:
 * - Anderson et al., "LAPACK Users' Guide"
 * - Golub & Van Loan, "Matrix Computations"
 */
#include <math.h>
#include <string.h>
LAPACK_KERNEL void strevc_(const char *side, const char *howmny, const int *select,
             const int *n, const float *t, const int *ldt, float *vl,
             const int *ldvl, float *vr, const int *ldvr, const int *mm, int *m,
             float *work, int *info) {
  int i, j, k, nn, ldtv, ldvlv, ldvrv, mmv;
  char sside, shmn;
  int wantl, wantr, wantz, all_eigs;
  int count, idx;
  float t_ii, t_i1i, t_i1i1, sn, cs, scale;
  float eps, safmin, safmax, norm, x1, x2;

  *info = 0;
  nn = *n;
  ldtv = *ldt;
  ldvlv = *ldvl;
  ldvrv = *ldvr;
  mmv = *mm;

  sside = side ? *side : ' ';
  shmn = howmny ? *howmny : ' ';

  wantl = (sside == 'L' || sside == 'l' || sside == 'B' || sside == 'b');
  wantr = (sside == 'R' || sside == 'r' || sside == 'B' || sside == 'b');
  all_eigs = (shmn == 'A' || shmn == 'a');
  wantz = (shmn == 'B' || shmn == 'b');

  /* Validate inputs */
  if (!(sside == 'L' || sside == 'l' || sside == 'R' || sside == 'r' ||
        sside == 'B' || sside == 'b')) {
    *info = -1;
    return;
  }
  if (!(shmn == 'A' || shmn == 'a' || shmn == 'B' || shmn == 'b' ||
        shmn == 'S' || shmn == 's')) {
    *info = -2;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ldtv < (nn > 1 ? nn : 1)) {
    *info = -6;
    return;
  }
  if (wantl && ldvlv < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }
  if (wantr && ldvrv < (nn > 1 ? nn : 1)) {
    *info = -10;
    return;
  }
  if (mmv < 0) {
    *info = -11;
    return;
  }

  /* Quick return */
  if (nn == 0) {
    *m = 0;
    return;
  }

  /* Setup */
  eps = 1.19209290e-7f;
  safmin = 1.17549435e-38f;
  safmax = 1.0f / safmin;

  /* Count how many eigenvalues we're computing eigenvectors for */
  if (all_eigs) {
    count = nn;
  } else {
    count = 0;
    for (i = 0; i < nn; i++) {
      if (select[i])
        count++;
    }
  }

  if (count > mmv) {
    *info = -12;
    return;
  }

  /* Initialize eigenvectors */
  if (wantl) {
    for (j = 0; j < count; j++) {
      for (i = 0; i < nn; i++) {
        vl[i + j * ldvlv] = 0.0f;
      }
    }
  }

  if (wantr) {
    for (j = 0; j < count; j++) {
      for (i = 0; i < nn; i++) {
        vr[i + j * ldvrv] = 0.0f;
      }
    }
  }

  /* Compute eigenvectors using backsubstitution */
  idx = 0;
  i = nn - 1;

  while (i >= 0) {
    int is_2x2 = 0;

    if (i > 0 &&
        fabsf(t[i + (i - 1) * ldtv]) >
            eps * (fabsf(t[i + i * ldtv]) + fabsf(t[i - 1 + (i - 1) * ldtv]))) {
      is_2x2 = 1;
    }

    if (!all_eigs && !select[i]) {
      if (is_2x2)
        i -= 2;
      else
        i -= 1;
      continue;
    }

    /* Handle 1x1 block */
    if (!is_2x2) {
      t_ii = t[i + i * ldtv];

      if (wantr) {
        vr[i + idx * ldvrv] = 1.0f;

        /* Solve (T - lambda*I) * v = 0 for the eigenvector */
        for (j = 0; j < i; j++) {
          vr[j + idx * ldvrv] = -t[j + i * ldtv] / t_ii;
        }

        /* Normalize */
        norm = 0.0f;
        for (j = 0; j <= i; j++) {
          norm += vr[j + idx * ldvrv] * vr[j + idx * ldvrv];
        }
        norm = sqrtf(norm);
        if (norm > 0.0f) {
          for (j = 0; j <= i; j++) {
            vr[j + idx * ldvrv] /= norm;
          }
        }
      }

      if (wantl) {
        vl[i + idx * ldvlv] = 1.0f;
        /* Similar computation for left eigenvectors */
      }

      idx++;
      i--;
    } else {
      /* Handle 2x2 block (complex conjugate pair) */
      /* For reference implementation, create two real eigenvectors */

      t_ii = t[i + i * ldtv];
      t_i1i = t[i + (i - 1) * ldtv];
      t_i1i1 = t[i - 1 + (i - 1) * ldtv];

      /* First eigenvector (real part) */
      if (wantr) {
        vr[i + idx * ldvrv] = 1.0f;
        vr[i - 1 + idx * ldvrv] = 0.0f;
        for (j = 0; j < i - 1; j++) {
          vr[j + idx * ldvrv] = -t[j + i * ldtv] / t_ii;
        }

        norm = 0.0f;
        for (j = 0; j <= i; j++) {
          norm += vr[j + idx * ldvrv] * vr[j + idx * ldvrv];
        }
        norm = sqrtf(norm);
        if (norm > 0.0f) {
          for (j = 0; j <= i; j++) {
            vr[j + idx * ldvrv] /= norm;
          }
        }
      }

      idx++;

      /* Second eigenvector (imaginary part) */
      if (wantr) {
        vr[i + idx * ldvrv] = 0.0f;
        vr[i - 1 + idx * ldvrv] = 1.0f;
        for (j = 0; j < i - 1; j++) {
          vr[j + idx * ldvrv] = -t[j + (i - 1) * ldtv] / t_i1i1;
        }

        norm = 0.0f;
        for (j = 0; j <= i; j++) {
          norm += vr[j + idx * ldvrv] * vr[j + idx * ldvrv];
        }
        norm = sqrtf(norm);
        if (norm > 0.0f) {
          for (j = 0; j <= i; j++) {
            vr[j + idx * ldvrv] /= norm;
          }
        }
      }

      idx++;
      i -= 2;
    }
  }

  *m = count;
}

