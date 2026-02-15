/* Symmetric matrix norm */
#include "blas_complex.h"
#include <math.h>

LAPACK_AUX
float clansy_(char *norm, char *uplo, int *n, float_complex *a, int *lda,
              float *work) {
  float val = 0.0f;

  if (*norm == 'F' || *norm == 'f') {
    /* Frobenius */
    for (int i = 0; i < *n; i++) {
      val += __real__(a[i + i * (*lda)]) * __real__(a[i + i * (*lda)]);
      for (int j = i + 1; j < *n; j++) {
        float mag =
            2.0f * (__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                    __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
        val += mag;
      }
    }
    return sqrtf(val);
  } else if (*norm == 'M' || *norm == 'm') {
    /* Max element */
    for (int i = 0; i < *n; i++) {
      for (int j = 0; j < *n; j++) {
        float mag =
            sqrtf(__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                  __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
        if (mag > val)
          val = mag;
      }
    }
    return val;
  } else if (*norm == 'O' || *norm == 'o') {
    /* One norm */
    for (int j = 0; j < *n; j++) {
      float sum = 0.0f;
      for (int i = 0; i < *n; i++) {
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
double zlansy_(char *norm, char *uplo, int *n, double_complex *a, int *lda,
               double *work) {
  double val = 0.0;

  if (*norm == 'F' || *norm == 'f') {
    for (int i = 0; i < *n; i++) {
      val += __real__(a[i + i * (*lda)]) * __real__(a[i + i * (*lda)]);
      for (int j = i + 1; j < *n; j++) {
        double mag =
            2.0 * (__real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
                   __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]));
        val += mag;
      }
    }
    return sqrt(val);
  } else if (*norm == 'M' || *norm == 'm') {
    for (int i = 0; i < *n; i++) {
      for (int j = 0; j < *n; j++) {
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
      for (int i = 0; i < *n; i++) {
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


