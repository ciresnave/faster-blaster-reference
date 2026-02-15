#include <math.h>

/* ssycon - Estimate rcond of symmetric matrix from its factorization */
LAPACK_KERNEL void ssycon_(const char *uplo, const int *n, const float *a, const int *lda,
             const int *ipiv, const float *anorm, float *rcond, float *work,
             int *info) {
  int nn = *n, ldav = *lda;
  int upper = (uplo && (uplo[0] == 'U' || uplo[0] == 'u'));
  *info = 0;
  *rcond = 0.0f;

  if (!uplo || (!upper && !(uplo[0] == 'L' || uplo[0] == 'l'))) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (ldav < (nn > 1 ? nn : 1)) {
    *info = -4;
    return;
  }
  if (*anorm < 0.0f) {
    *info = -6;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }
  if (*anorm == 0.0f)
    return;

  float mind = INFINITY;
  if (upper) {
    for (int j = 0; j < nn; j++) {
      float d = fabsf(a[j + j * ldav]);
      if (d < mind)
        mind = d;
    }
  } else {
    for (int i = 0; i < nn; i++) {
      float d = fabsf(a[i + i * ldav]);
      if (d < mind)
        mind = d;
    }
  }

  if (!isfinite(mind) || mind <= 0.0f)
    return;

  float est = mind / (*anorm);
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}
for (int j = 0; j < nn; j++) {
  float d = fabsf(a[j * ld + j]);
  if (d < mind)
    mind = d;
}
}
else {
  for (int j = 0; j < nn; j++) {
    float d = fabsf(a[j + j * ld]);
    if (d < mind)
      mind = d;
  }
}

if (!isfinite(mind) || mind <= 0.0f)
  return;
float est = mind / *anorm;
if (est > 1.0f)
  est = 1.0f;
*rcond = est;
}

