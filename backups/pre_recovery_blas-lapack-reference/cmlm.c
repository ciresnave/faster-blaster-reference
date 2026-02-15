/* Generate random matrix via middle Householder transformations */
#include "blas_complex.h"
#include <math.h>

LAPACK_AUX void cmlm_(int *m, int *n, float_complex *a, int *lda,
                         float_complex *tau, unsigned int *iseed,
                         float_complex *work, int *info) {
  *info = 0;

  for (int i = 0; i < *m; i++) {
    for (int j = 0; j < *n; j++) {
      float r = ((float)rand()) / RAND_MAX;
      float phi = 2.0f * 3.14159265f * ((float)rand()) / RAND_MAX;
      a[i + j * (*lda)] = (float_complex){r * cosf(phi), r * sinf(phi)};
    }
  }

  int minmn = (*m < *n) ? *m : *n;
  for (int j = 0; j < minmn; j++) {
    float norm = 0.0f;
    for (int i = 0; i < *m; i++) {
      norm += __real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
              __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]);
    }
    norm = sqrtf(norm);
    tau[j] = (float_complex){norm / *m, 0.0f};
  }
}
LAPACK_AUX void zmlm_(int *m, int *n, double_complex *a, int *lda,
                         double_complex *tau, unsigned int *iseed,
                         double_complex *work, int *info) {
  *info = 0;

  for (int i = 0; i < *m; i++) {
    for (int j = 0; j < *n; j++) {
      double r = ((double)rand()) / RAND_MAX;
      double phi = 2.0 * 3.14159265358979 * ((double)rand()) / RAND_MAX;
      a[i + j * (*lda)] = (double_complex){r * cos(phi), r * sin(phi)};
    }
  }

  int minmn = (*m < *n) ? *m : *n;
  for (int j = 0; j < minmn; j++) {
    double norm = 0.0;
    for (int i = 0; i < *m; i++) {
      norm += __real__(a[i + j * (*lda)]) * __real__(a[i + j * (*lda)]) +
              __imag__(a[i + j * (*lda)]) * __imag__(a[i + j * (*lda)]);
    }
    norm = sqrt(norm);
    tau[j] = (double_complex){norm / *m, 0.0};
  }
}


