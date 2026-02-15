#include <float.h>
#include <math.h>

/* Positive definite packed equilibration */
LAPACK_KERNEL void sppequ_(const char *uplo, const int *n, const float *ap, float *s,
             float *scond, float *amax, int *info) {
  int nn = *n;
  *info = 0;
  *amax = 0.0f;

  if (!uplo ||
      !(uplo[0] == 'U' || uplo[0] == 'u' || uplo[0] == 'L' || uplo[0] == 'l')) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nn == 0) {
    *scond = 1.0f;
    return;
  }

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  float smin = FLT_MAX;
  float smax = 0.0f;

  if (upper) {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      float ajj = ap[idx + j];
      if (ajj <= 0.0f) {
        *info = j + 1;
        return;
      }
      s[j] = 1.0f / sqrtf(ajj);
      *amax = fmaxf(*amax, ajj);
      smin = fminf(smin, ajj);
      smax = fmaxf(smax, ajj);
      idx += j + 1;
    }
  } else {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      float ajj = ap[idx];
      if (ajj <= 0.0f) {
        *info = j + 1;
        return;
      }
      s[j] = 1.0f / sqrtf(ajj);
      *amax = fmaxf(*amax, ajj);
      smin = fminf(smin, ajj);
      smax = fmaxf(smax, ajj);
      idx += nn - j;
    }
  }

  *scond = sqrtf(smin / smax);
}

