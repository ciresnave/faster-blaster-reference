/* SGEBAK: Transform eigenvectors back after balancing (single) */
#include <math.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL void sgebak_(const char *job, const char *side, const int *n, const int *ilo,
             const int *ihi, const float *scale, const int *m, float *v,
             const int *ldv, int *info) {
  /* SGEBAK: Transform eigenvectors to those of original matrix
   * Reverse the balancing transformation from SGEBAL
   */

  int nn = *n;
  int mm = *m;
  int iloo = *ilo - 1; // Convert to 0-based
  int ihii = *ihi - 1;
  int rightv = (side[0] == 'R' || side[0] == 'r');
  int leftv = (side[0] == 'L' || side[0] == 'l');

  *info = 0;

  if (!(job[0] == 'N' || job[0] == 'n' || job[0] == 'P' || job[0] == 'p' ||
        job[0] == 'S' || job[0] == 's' || job[0] == 'B' || job[0] == 'b')) {
    *info = -1;
  } else if (!rightv && !leftv) {
    *info = -2;
  } else if (nn < 0) {
    *info = -3;
  } else if (iloo < 0 || iloo >= nn) {
    *info = -4;
  } else if (ihii < iloo || ihii >= nn) {
    *info = -5;
  } else if (mm < 0) {
    *info = -7;
  } else if (*ldv < MAX(1, nn)) {
    *info = -9;
  }

  if (*info != 0)
    return;
  if (nn == 0 || mm == 0)
    return;
  if (job[0] == 'N' || job[0] == 'n')
    return;

  // Backward scaling transformation
  if (iloo < ihii) {
    for (int i = iloo; i <= ihii; i++) {
      float s = scale[i];
      if (rightv) {
        for (int j = 0; j < mm; j++) {
          v[i + j * (*ldv)] *= s;
        }
      } else {
        for (int j = 0; j < mm; j++) {
          v[i + j * (*ldv)] /= s;
        }
      }
    }
  }

  // Backward permutation
  if (job[0] == 'P' || job[0] == 'p' || job[0] == 'B' || job[0] == 'b') {
    if (rightv) {
      // Right eigenvectors: backward column permutation
      for (int i = iloo - 1; i >= 0; i--) {
        int k = (int)scale[i];
        if (k != i) {
          for (int j = 0; j < mm; j++) {
            float temp = v[i + j * (*ldv)];
            v[i + j * (*ldv)] = v[k + j * (*ldv)];
            v[k + j * (*ldv)] = temp;
          }
        }
      }

      for (int i = ihii + 1; i < nn; i++) {
        int k = (int)scale[i];
        if (k != i) {
          for (int j = 0; j < mm; j++) {
            float temp = v[i + j * (*ldv)];
            v[i + j * (*ldv)] = v[k + j * (*ldv)];
            v[k + j * (*ldv)] = temp;
          }
        }
      }
    } else {
      // Left eigenvectors: forward column permutation
      for (int i = 0; i < iloo; i++) {
        int k = (int)scale[i];
        if (k != i) {
          for (int j = 0; j < mm; j++) {
            float temp = v[i + j * (*ldv)];
            v[i + j * (*ldv)] = v[k + j * (*ldv)];
            v[k + j * (*ldv)] = temp;
          }
        }
      }

      for (int i = ihii + 1; i < nn; i++) {
        int k = (int)scale[i];
        if (k != i) {
          for (int j = 0; j < mm; j++) {
            float temp = v[i + j * (*ldv)];
            v[i + j * (*ldv)] = v[k + j * (*ldv)];
            v[k + j * (*ldv)] = temp;
          }
        }
      }
    }
  }
}

