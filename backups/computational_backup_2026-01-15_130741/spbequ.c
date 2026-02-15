#include <ctype.h>
#include <float.h>
#include <math.h>

/* Symmetric positive definite band equilibration */
LAPACK_KERNEL void spbequ_(const char *uplo, const int *n, const int *kd, const float *ab,
             const int *ldab, float *s, float *scond, float *amax, int *info) {
  int nn = *n, kdv = *kd, ld = *ldab;
  int upper = (uplo && (uplo[0] == 'U' || uplo[0] == 'u'));
  *info = 0;
  *amax = 0.0f;

  if (!uplo || (!upper && !(uplo[0] == 'L' || uplo[0] == 'l'))) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (kdv < 0) {
    *info = -3;
    return;
  }
  if (ld < kdv + 1) {
    *info = -5;
    return;
  }
  if (nn == 0) {
    *scond = 1.0f;
    return;
  }

  float smin = FLT_MAX, smax = 0.0f;
  for (int j = 0; j < nn; j++) {
    int diag_row = upper ? kdv : 0;
    float ajj = ab[diag_row + j * ld];
    if (ajj <= 0.0f) {
      *info = j + 1;
      return;
    }
    s[j] = 1.0f / sqrtf(ajj);
    if (ajj < smin)
      smin = ajj;
    if (ajj > smax)
      smax = ajj;
    if (ajj > *amax)
      *amax = ajj;
  }

  *scond = smin / smax;
}

