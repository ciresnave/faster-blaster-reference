#include <math.h>

LAPACK_AUX void slarfg_(int *n, float *alpha, float *x, int *incx,
                           float *tau) {
  int nn = *n;
  if (nn <= 1) {
    *tau = 0.0f;
    return;
  }

  float xnorm = 0.0f;
  int inc = *incx;
  int ix = 0;
  for (int i = 0; i < nn - 1; i++) {
    float temp = fabsf(x[ix]);
    xnorm += temp * temp;
    ix += inc;
  }
  xnorm = sqrtf(xnorm);

  if (xnorm == 0.0f) {
    *tau = 0.0f;
  } else {
    float beta = -fabsf(*alpha) - xnorm;
    float safmin = 1e-38f;
    float tau_val = (beta - *alpha) / beta;
    ix = 0;
    for (int i = 0; i < nn - 1; i++) {
      x[ix] = x[ix] / (*alpha - beta);
      ix += inc;
    }
    *alpha = beta;
    *tau = tau_val;
  }
}


