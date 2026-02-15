/* Generate random vector */
#include "blas_complex.h"
#include <math.h>
#include <stdlib.h>

static float random_f() { return ((float)rand()) / (float)RAND_MAX; }
static double random_d() { return ((double)rand()) / (double)RAND_MAX; }
LAPACK_AUX void clarnv_(int *idist, unsigned int *iseed, int *n,
                           float_complex *x) {
  if (*idist == 1) {
    // Uniform on [0, 1]
    for (int i = 0; i < *n; i++) {
      x[i] = (float_complex){random_f(), random_f()};
    }
  } else if (*idist == 2) {
    // Normal distribution
    for (int i = 0; i < *n; i++) {
      float u1 = random_f() + 1e-8f;
      float u2 = random_f() + 1e-8f;
      float r = sqrtf(-2.0f * logf(u1));
      float theta = 2.0f * 3.14159265f * u2;
      x[i] = (float_complex){r * cosf(theta), r * sinf(theta)};
    }
  } else {
    // Default: uniform
    for (int i = 0; i < *n; i++) {
      x[i] = (float_complex){random_f(), random_f()};
    }
  }
}
LAPACK_AUX void zlarnv_(int *idist, unsigned int *iseed, int *n,
                           double_complex *x) {
  if (*idist == 1) {
    for (int i = 0; i < *n; i++) {
      x[i] = (double_complex){random_d(), random_d()};
    }
  } else if (*idist == 2) {
    for (int i = 0; i < *n; i++) {
      double u1 = random_d() + 1e-14;
      double u2 = random_d() + 1e-14;
      double r = sqrt(-2.0 * log(u1));
      double theta = 2.0 * 3.14159265358979 * u2;
      x[i] = (double_complex){r * cos(theta), r * sin(theta)};
    }
  } else {
    for (int i = 0; i < *n; i++) {
      x[i] = (double_complex){random_d(), random_d()};
    }
  }
}
LAPACK_AUX void slarnv_(int *idist, unsigned int *iseed, int *n, float *x) {
  if (*idist == 1) {
    for (int i = 0; i < *n; i++) {
      x[i] = random_f();
    }
  } else if (*idist == 2) {
    for (int i = 0; i < *n; i++) {
      float u1 = random_f() + 1e-8f;
      float u2 = random_f() + 1e-8f;
      x[i] = sqrtf(-2.0f * logf(u1)) * cosf(2.0f * 3.14159265f * u2);
    }
  } else {
    for (int i = 0; i < *n; i++) {
      x[i] = random_f();
    }
  }
}
LAPACK_AUX void dlarnv_(int *idist, unsigned int *iseed, int *n, double *x) {
  if (*idist == 1) {
    for (int i = 0; i < *n; i++) {
      x[i] = random_d();
    }
  } else if (*idist == 2) {
    for (int i = 0; i < *n; i++) {
      double u1 = random_d() + 1e-14;
      double u2 = random_d() + 1e-14;
      x[i] = sqrt(-2.0 * log(u1)) * cos(2.0 * 3.14159265358979 * u2);
    }
  } else {
    for (int i = 0; i < *n; i++) {
      x[i] = random_d();
    }
  }
}


