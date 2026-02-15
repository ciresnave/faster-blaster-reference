/*
 * STGEVC - Generalized Schur eigenvectors (single precision)
 * Solves (S - lambda*P) x = 0 using backsubstitution
 */
#include <math.h>

LAPACK_KERNEL void stgevc_(const char *side, const char *howmny, const int *select,
             const int *n, const float *s, const int *lds, const float *p,
             const int *ldp, float *vl, const int *ldvl, float *vr,
             const int *ldvr, const int *mm, int *m, float *work, int *iwork,
             int *info) {
  int i, j, k, nn, mmv, ldsv, ldpv, ldvlv, ldvrv, cnt;
  float norm;
  const float safmin = 1.17549435e-38f;
  const float eps = 5.96e-8f;

  *info = 0;
  nn = *n;
  mmv = *mm;
  ldsv = *lds;
  ldpv = *ldp;
  ldvlv = *ldvl;
  ldvrv = *ldvr;

  char sside = side ? *side : ' ';
  char shmn = howmny ? *howmny : ' ';
  int wantl = (sside == 'L' || sside == 'l' || sside == 'B' || sside == 'b');
  int wantr = (sside == 'R' || sside == 'r' || sside == 'B' || sside == 'b');
  int allv = (shmn == 'A' || shmn == 'a');
  int somev = (shmn == 'S' || shmn == 's');

  /* Validate inputs */
  if (!(sside == 'L' || sside == 'l' || sside == 'R' || sside == 'r' ||
        sside == 'B' || sside == 'b')) {
    *info = -1;
    return;
  }
  if (!allv && !somev) {
    *info = -2;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (ldsv < (nn > 1 ? nn : 1)) {
    *info = -6;
    return;
  }
  if (ldpv < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }
  if (wantl && ldvlv < (nn > 1 ? nn : 1)) {
    *info = -10;
    return;
  }
  if (wantr && ldvrv < (nn > 1 ? nn : 1)) {
    *info = -12;
    return;
  }

  if (nn == 0) {
    *m = 0;
    return;
  }

  cnt = 0;

  /* Process each eigenvalue */
  for (j = 0; j < nn; j++) {
    if (somev && !select[j])
      continue;

    if (wantr && cnt < mmv) {
      /* Right eigenvector */
      for (i = 0; i < nn; i++) {
        vr[i + cnt * ldvrv] = 0.0f;
      }
      vr[j + cnt * ldvrv] = 1.0f;

      /* Solve (S - lambda*P) x = 0 via backsubstitution */
      float lambda_real = s[j + j * ldsv];
      float lambda_imag = 0.0f; /* Real eigenvalue for now */
      float p_jj = p[j + j * ldpv];

      for (i = j - 1; i >= 0; i--) {
        float sum = 0.0f;
        for (k = i + 1; k <= j; k++) {
          sum += (s[i + k * ldsv] - lambda_real * p[i + k * ldpv]) *
                 vr[k + cnt * ldvrv];
        }

        float denom = s[i + i * ldsv] - lambda_real * p[i + i * ldpv];
        if (fabsf(denom) > safmin) {
          vr[i + cnt * ldvrv] = -sum / denom;
        }
      }

      /* Normalize */
      norm = 0.0f;
      for (i = 0; i < nn; i++) {
        norm += vr[i + cnt * ldvrv] * vr[i + cnt * ldvrv];
      }
      norm = sqrtf(norm);

      if (norm > 0.0f) {
        for (i = 0; i < nn; i++) {
          vr[i + cnt * ldvrv] /= norm;
        }
      }
      cnt++;
    }
  }

  *m = cnt;
}

