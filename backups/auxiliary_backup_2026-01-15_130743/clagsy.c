/* Generate random symmetric/Hermitian matrix */
#include "blas_complex.h"
#include <math.h>
#include <stdlib.h>

static float random_f() { return ((float)rand()) / (float)RAND_MAX; }
static double random_d() { return ((double)rand()) / (double)RAND_MAX; }
LAPACK_AUX void clagsy_(int *n, int *k, float *d, float_complex *a, int *lda,
                           unsigned int *iseed, float_complex *work,
                           int *info) {
  *info = 0;

  for (int i = 0; i < *n; i++) {
    for (int j = 0; j < *n; j++) {
      float r = random_f();
      float phi = 2.0f * 3.14159265f * random_f();
      a[i + j * (*lda)] = (float_complex){r * cosf(phi), r * sinf(phi)};
    }
  }

  // Symmetrize: A = (A + A^H) / 2
  for (int i = 0; i < *n; i++) {
    a[i + i * (*lda)] =
        (float_complex){__real__(a[i + i * (*lda)]) + d[i], 0.0f};
    for (int j = i + 1; j < *n; j++) {
      float_complex aij = a[i + j * (*lda)];
      float_complex aji = (float_complex){__real__(a[j + i * (*lda)]),
                                          -__imag__(a[j + i * (*lda)])};
      a[i + j * (*lda)] =
          (float_complex){(__real__(aij) + __real__(aji)) * 0.5f,
                          (__imag__(aij) + __imag__(aji)) * 0.5f};
      a[j + i * (*lda)] =
          (float_complex){(__real__(aij) + __real__(aji)) * 0.5f,
                          -(__imag__(aij) + __imag__(aji)) * 0.5f};
    }
  }
}
LAPACK_AUX void zlagsy_(int *n, int *k, double *d, double_complex *a,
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

  for (int i = 0; i < *n; i++) {
    a[i + i * (*lda)] =
        (double_complex){__real__(a[i + i * (*lda)]) + d[i], 0.0};
    for (int j = i + 1; j < *n; j++) {
      double_complex aij = a[i + j * (*lda)];
      double_complex aji = (double_complex){__real__(a[j + i * (*lda)]),
                                            -__imag__(a[j + i * (*lda)])};
      a[i + j * (*lda)] =
          (double_complex){(__real__(aij) + __real__(aji)) * 0.5,
                           (__imag__(aij) + __imag__(aji)) * 0.5};
      a[j + i * (*lda)] =
          (double_complex){(__real__(aij) + __real__(aji)) * 0.5,
                           -(__imag__(aij) + __imag__(aji)) * 0.5};
    }
  }
}


