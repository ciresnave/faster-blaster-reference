/* Generate random triangular matrix */
#include "blas_complex.h"
#include <math.h>
#include <stdlib.h>

static float random_f() { return ((float)rand()) / (float)RAND_MAX; }
static double random_d() { return ((double)rand()) / (double)RAND_MAX; }
LAPACK_AUX void clarnt_(char *uplo, char *diag, int *n, float_complex *a,
                           int *lda, unsigned int *iseed, float_complex *work,
                           int *info) {
  *info = 0;

  // Initialize full matrix
  for (int i = 0; i < *n; i++) {
    for (int j = 0; j < *n; j++) {
      float r = random_f();
      float phi = 2.0f * 3.14159265f * random_f();
      a[i + j * (*lda)] = (float_complex){r * cosf(phi), r * sinf(phi)};
    }
  }

  // Keep only triangular part
  if (*uplo == 'U' || *uplo == 'u') {
    for (int i = 0; i < *n; i++)
      for (int j = 0; j < i; j++)
        a[i + j * (*lda)] = (float_complex){0.0f, 0.0f};
  } else {
    for (int i = 0; i < *n; i++)
      for (int j = i + 1; j < *n; j++)
        a[i + j * (*lda)] = (float_complex){0.0f, 0.0f};
  }

  // Set unit diagonal if needed
  if (*diag == 'U' || *diag == 'u') {
    for (int i = 0; i < *n; i++)
      a[i + i * (*lda)] = (float_complex){1.0f, 0.0f};
  }
}
LAPACK_AUX void zlarnt_(char *uplo, char *diag, int *n, double_complex *a,
                           int *lda, unsigned int *iseed, double_complex *work,
                           int *info) {
  *info = 0;

  for (int i = 0; i < *n; i++) {
    for (int j = 0; j < *n; j++) {
      double r = random_d();
      double phi = 2.0 * 3.14159265358979 * random_d();
      a[i + j * (*lda)] = (double_complex){r * cos(phi), r * sin(phi)};
    }
  }

  if (*uplo == 'U' || *uplo == 'u') {
    for (int i = 0; i < *n; i++)
      for (int j = 0; j < i; j++)
        a[i + j * (*lda)] = (double_complex){0.0, 0.0};
  } else {
    for (int i = 0; i < *n; i++)
      for (int j = i + 1; j < *n; j++)
        a[i + j * (*lda)] = (double_complex){0.0, 0.0};
  }

  if (*diag == 'U' || *diag == 'u') {
    for (int i = 0; i < *n; i++)
      a[i + i * (*lda)] = (double_complex){1.0, 0.0};
  }
}


