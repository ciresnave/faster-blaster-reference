/* Generate random general matrix */
#include "blas_complex.h"
#include <math.h>

static float random_f() { return ((float)rand()) / (float)RAND_MAX; }
static double random_d() { return ((double)rand()) / (double)RAND_MAX; }
LAPACK_AUX void clagge_(int *m, int *n, int *kl, int *ku, float *d,
                           float_complex *a, int *lda, unsigned int *iseed,
                           float_complex *work, int *info) {
  *info = 0;

  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *m; i++) {
      float r = random_f();
      float phi = 2.0f * 3.14159265f * random_f();
      a[i + j * (*lda)] = (float_complex){r * cosf(phi), r * sinf(phi)};

      // Apply D scaling on diagonal
      if (i == j && i < *m && i < *n) {
        __real__(a[i + j * (*lda)]) *= d[i];
        __imag__(a[i + j * (*lda)]) *= d[i];
      }
    }
  }
}
LAPACK_AUX void zlagge_(int *m, int *n, int *kl, int *ku, double *d,
                           double_complex *a, int *lda, unsigned int *iseed,
                           double_complex *work, int *info) {
  *info = 0;

  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *m; i++) {
      double r = random_d();
      double phi = 2.0 * 3.14159265358979 * random_d();
      a[i + j * (*lda)] = (double_complex){r * cos(phi), r * sin(phi)};

      if (i == j && i < *m && i < *n) {
        __real__(a[i + j * (*lda)]) *= d[i];
        __imag__(a[i + j * (*lda)]) *= d[i];
      }
    }
  }
}


