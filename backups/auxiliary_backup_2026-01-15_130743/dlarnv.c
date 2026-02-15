/**
 * @file dlarnv.c
 * @brief DLARNV - Generate random vector with specified distribution
 * idist: 1 = uniform (0,1), 2 = uniform (-1,1), 3 = normal (0,1)
 */

#include <math.h>
#include <stdlib.h>

LAPACK_AUX void dlarnv_(int *idist, int *iseed, int *n, double *x) {
  if (*n <= 0)
    return;

  // Simple pseudorandom generation using iseed
  for (int i = 0; i < *n; i++) {
    // Update seed (simple LCG)
    iseed[0] = (iseed[0] * 1103515245 + 12345) & 0x7fffffff;
    double uni = (double)iseed[0] / (double)0x7fffffff;

    switch (*idist) {
    case 1: // Uniform [0,1]
      x[i] = uni;
      break;
    case 2: // Uniform [-1,1]
      x[i] = 2.0 * uni - 1.0;
      break;
    case 3: // Normal (0,1) using Box-Muller
      if (i + 1 < *n) {
        iseed[0] = (iseed[0] * 1103515245 + 12345) & 0x7fffffff;
        double uni2 = (double)iseed[0] / (double)0x7fffffff;
        double r = sqrt(-2.0 * log(uni + 1e-10));
        double theta = 2.0 * 3.14159265358979323846 * uni2;
        x[i] = r * cos(theta);
        x[i + 1] = r * sin(theta);
        i++;
      } else {
        x[i] = sqrt(-2.0 * log(uni + 1e-10)) *
               cos(2.0 * 3.14159265358979323846 * uni);
      }
      break;
    default:
      x[i] = 0.0;
    }
  }
}


