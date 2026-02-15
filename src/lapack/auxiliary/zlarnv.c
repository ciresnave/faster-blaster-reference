/* zlarnv - Generate random complex vector */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
static double random_uniform() { return ((double)rand()) / ((double)RAND_MAX); }
LAPACK_AUX void zlarnv_(int *idist, int *iseed, int *n, double *x) {
  if (!idist || !iseed || !n || !x)
    return;

  int nn = *n;
  int dist = *idist;

  // Seed random number generator (simple approach)
  if (iseed[0] >= 0) {
    srand((unsigned int)(iseed[0] + iseed[1] * 4096 + iseed[2] * 4096 * 4096));
  }

  if (dist == 1) {
    // Uniform distribution on [0, 1] + [0, 1]i
    for (int i = 0; i < nn; i++) {
      x[2 * i] = random_uniform();     // real
      x[2 * i + 1] = random_uniform(); // imag
    }
  } else if (dist == 2) {
    // Uniform distribution on [-1, 1] + [-1, 1]i
    for (int i = 0; i < nn; i++) {
      x[2 * i] = 2.0 * random_uniform() - 1.0;
      x[2 * i + 1] = 2.0 * random_uniform() - 1.0;
    }
  } else if (dist == 3) {
    // Normal distribution (Box-Muller transform)
    for (int i = 0; i < nn; i++) {
      double u1 = random_uniform();
      double u2 = random_uniform();
      // Avoid log(0)
      if (u1 < 1e-16)
        u1 = 1e-16;
      double r = sqrt(-2.0 * log(u1));
      double theta = 2.0 * 3.14159265358979323846 * u2;
      x[2 * i] = r * cos(theta);
      x[2 * i + 1] = r * sin(theta);
    }
  } else if (dist == 4) {
    // Uniform on unit circle
    for (int i = 0; i < nn; i++) {
      double theta = 2.0 * 3.14159265358979323846 * random_uniform();
      x[2 * i] = cos(theta);
      x[2 * i + 1] = sin(theta);
    }
  } else {
    // Default: real uniform [0, 1]
    for (int i = 0; i < nn; i++) {
      x[2 * i] = random_uniform();
      x[2 * i + 1] = 0.0;
    }
  }
}


