#include <math.h>

LAPACK_AUX
float slanhs_(char *norm, int *n, float *a, int *lda, float *work) {
  int nn = *n, ldav = *lda;
  float value = 0.0f;

  if (nn == 0)
    return 0.0f;

  if (*norm == 'M' || *norm == 'm') {
    for (int j = 0; j < nn; j++) {
      int imax = (j + 1 < nn) ? j + 1 : nn - 1;
      for (int i = 0; i <= imax; i++) {
        float temp = fabsf(a[i + j * ldav]);
        if (temp > value)
          value = temp;
      }
    }
  }

  return value;
}


