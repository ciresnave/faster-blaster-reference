/* Generate random non-symmetric banded matrix */
#include "blas_complex.h"
#include <math.h>

LAPACK_AUX void cnstb_(int *n, int *kl, int *ku, float_complex *ab,
                          int *ldab, unsigned int *iseed, float_complex *work,
                          int *info) {
  *info = 0;

  // Fill banded matrix with random values
  for (int j = 0; j < *n; j++) {
    int i_min = (j - *ku >= 0) ? j - *ku : 0;
    int i_max = (j + *kl < *n) ? j + *kl : *n - 1;

    for (int i = i_min; i <= i_max; i++) {
      float r = ((float)rand()) / RAND_MAX;
      float phi = 2.0f * 3.14159265f * ((float)rand()) / RAND_MAX;
      int idx = *ku + i - j + j * (*ldab);
      ab[idx] = (float_complex){r * cosf(phi), r * sinf(phi)};
    }
  }
}
LAPACK_AUX void znstb_(int *n, int *kl, int *ku, double_complex *ab,
                          int *ldab, unsigned int *iseed, double_complex *work,
                          int *info) {
  *info = 0;

  for (int j = 0; j < *n; j++) {
    int i_min = (j - *ku >= 0) ? j - *ku : 0;
    int i_max = (j + *kl < *n) ? j + *kl : *n - 1;

    for (int i = i_min; i <= i_max; i++) {
      double r = ((double)rand()) / RAND_MAX;
      double phi = 2.0 * 3.14159265358979 * ((double)rand()) / RAND_MAX;
      int idx = *ku + i - j + j * (*ldab);
      ab[idx] = (double_complex){r * cos(phi), r * sin(phi)};
    }
  }
}


