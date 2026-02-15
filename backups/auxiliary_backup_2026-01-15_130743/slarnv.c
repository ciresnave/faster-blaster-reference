/**
 * @file slarnv.c
 * @brief SLARNV - Generate random vector with specified distribution
 * idist: 1 = uniform (0,1), 2 = uniform (-1,1), 3 = normal (0,1)
 */

#include <math.h>
#include <stdlib.h>

LAPACK_AUX void slarnv_(int *idist, int *iseed, int *n, float *x) {
  if (*n <= 0)
    return;

  for (int i = 0; i < *n; i++) {
    iseed[0] = (iseed[0] * 1103515245 + 12345) & 0x7fffffff;
    float uni = (float)iseed[0] / (float)0x7fffffff;

    switch (*idist) {
    case 1:
      x[i] = uni;
      break;
    case 2:
      x[i] = 2.0f * uni - 1.0f;
      break;
    case 3:
      if (i + 1 < *n) {
        iseed[0] = (iseed[0] * 1103515245 + 12345) & 0x7fffffff;
        float uni2 = (float)iseed[0] / (float)0x7fffffff;
        float r = sqrtf(-2.0f * logf(uni + 1e-10f));
        float theta = 2.0f * 3.14159265358979323846f * uni2;
        x[i] = r * cosf(theta);
        x[i + 1] = r * sinf(theta);
        i++;
      } else {
        x[i] = sqrtf(-2.0f * logf(uni + 1e-10f)) *
               cosf(2.0f * 3.14159265358979323846f * uni);
      }
      break;
    default:
      x[i] = 0.0f;
    }
  }
}


