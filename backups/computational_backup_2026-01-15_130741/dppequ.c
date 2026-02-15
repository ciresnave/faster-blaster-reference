#include <float.h>
#include <math.h>

/* Positive definite packed equilibration */
LAPACK_KERNEL void dppequ_(const char *uplo, const int *n, const double *ap, double *s,
             double *scond, double *amax, int *info) {
  int nn = *n;
  *info = 0;
  *amax = 0.0;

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
    *scond = 1.0;
    return;
  }

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  double smin = DBL_MAX;
  double smax = 0.0;

  if (upper) {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      double ajj = ap[idx + j];
      if (ajj <= 0.0) {
        *info = j + 1;
        return;
      }
      s[j] = 1.0 / sqrt(ajj);
      *amax = fmax(*amax, ajj);
      smin = fmin(smin, ajj);
      smax = fmax(smax, ajj);
      idx += j + 1;
    }
  } else {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      double ajj = ap[idx];
      if (ajj <= 0.0) {
        *info = j + 1;
        return;
      }
      s[j] = 1.0 / sqrt(ajj);
      *amax = fmax(*amax, ajj);
      smin = fmin(smin, ajj);
      smax = fmax(smax, ajj);
      idx += nn - j;
    }
  }

  *scond = sqrt(smin / smax);
}

