/* clannb - Compute norm of general complex band matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX float clannb_(char *norm, int *n, int *kd, float *ab, int *ldab, float *work) {
  if (!norm || !n || !kd || !ab || !ldab)
    return 0.0f;

  int nn = *n, bandwidth = *kd, ld = *ldab;
  char ntype = *norm;
  float value = 0.0f;

  if (ntype == 'M' || ntype == 'm') {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i <= bandwidth; i++) {
        int idx = 2 * (i + j * ld);
        float re = ab[idx], im = ab[idx + 1];
        float mag = sqrtf(re * re + im * im);
        if (mag > value)
          value = mag;
      }
    }
  } else if (ntype == 'O' || ntype == 'o' || ntype == '1') {
    for (int j = 0; j < nn; j++) {
      float sum = 0.0f;
      for (int i = 0; i <= bandwidth; i++) {
        int idx = 2 * (i + j * ld);
        float re = ab[idx], im = ab[idx + 1];
        sum += sqrtf(re * re + im * im);
      }
      if (sum > value)
        value = sum;
    }
  } else if (ntype == 'F' || ntype == 'f') {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i <= bandwidth; i++) {
        int idx = 2 * (i + j * ld);
        float re = ab[idx], im = ab[idx + 1];
        value += re * re + im * im;
      }
    }
    value = sqrtf(value);
  }

  return value;
}


