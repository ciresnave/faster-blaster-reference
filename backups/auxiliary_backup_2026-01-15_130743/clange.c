/* Matrix norm computation */
#include "blas_complex.h"
#include <math.h>

LAPACK_AUX
float clange_(char *norm, int *m, int *n, float_complex *a, int *lda,
              float *work) {
  float val = 0.0f;

  if (*norm == 'F' || *norm == 'f') {
    /* Frobenius */
    for (int j = 0; j < *n; j++) {
      for (int i = 0; i < *m; i++) {
        val += __real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
               __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]);
      }
    }
    return sqrtf(val);
  } else if (*norm == 'M' || *norm == 'm') {
    /* Max */
    for (int j = 0; j < *n; j++) {
      for (int i = 0; i < *m; i++) {
        float mag =
            sqrtf(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                  __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
        if (mag > val)
          val = mag;
      }
    }
    return val;
  } else if (*norm == 'O' || *norm == 'o') {
    /* One (column) */
    for (int j = 0; j < *n; j++) {
      float sum = 0.0f;
      for (int i = 0; i < *m; i++) {
        sum += sqrtf(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                     __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
      }
      if (sum > val)
        val = sum;
    }
    return val;
  }
  return 0.0f;
}
double zlange_(char *norm, int *m, int *n, double_complex *a, int *lda,
               double *work) {
  double val = 0.0;

  if (*norm == 'F' || *norm == 'f') {
    for (int j = 0; j < *n; j++) {
      for (int i = 0; i < *m; i++) {
        val += __real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
               __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]);
      }
    }
    return sqrt(val);
  } else if (*norm == 'M' || *norm == 'm') {
    for (int j = 0; j < *n; j++) {
      for (int i = 0; i < *m; i++) {
        double mag =
            sqrt(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                 __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
        if (mag > val)
          val = mag;
      }
    }
    return val;
  } else if (*norm == 'O' || *norm == 'o') {
    for (int j = 0; j < *n; j++) {
      double sum = 0.0;
      for (int i = 0; i < *m; i++) {
        sum += sqrt(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                    __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
      }
      if (sum > val)
        val = sum;
    }
    return val;
  }
  return 0.0;
}


