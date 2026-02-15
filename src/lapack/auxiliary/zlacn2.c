/* zlacn2 - Complex 1-norm estimation via power iteration */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
LAPACK_AUX void zlacn2_(int *n, double *v, double *x, double *est, int *kase,
                           int *isave) {
  if (!n || !v || !x || !est || !kase || !isave)
    return;

  static int itmax = 5;
  static int iter = 0;
  static double est_old = 0.0;

  int nn = *n;

  if (*kase == 0) {
    // Initialize: x = 1/n * ones(n)
    for (int i = 0; i < nn; i++) {
      x[2 * i] = 1.0 / (double)nn; // real part
      x[2 * i + 1] = 0.0;          // imag part
    }
    *kase = 1;
    iter = 1;
    isave[0] = 1;
    return;
  }

  if (*kase == 1) {
    // Compute 1-norm of v
    if (iter == 1)
      est_old = 0.0;

    double sum = 0.0;
    for (int i = 0; i < nn; i++) {
      double re = v[2 * i], im = v[2 * i + 1];
      sum += sqrt(re * re + im * im);
    }
    *est = sum;

    if (sum <= est_old || iter >= itmax) {
      *kase = 0;
      return;
    }

    est_old = sum;

    // x = sign(v)
    for (int i = 0; i < nn; i++) {
      double re = v[2 * i], im = v[2 * i + 1];
      double mag = sqrt(re * re + im * im);
      if (mag > 0.0) {
        x[2 * i] = re / mag;
        x[2 * i + 1] = im / mag;
      } else {
        x[2 * i] = 1.0 / (double)nn;
        x[2 * i + 1] = 0.0;
      }
    }
    *kase = 2;
    isave[0] = 2;
    iter++;
    return;
  }

  if (*kase == 2) {
    // Find index of max magnitude in v
    int jmax = 0;
    double maxval = 0.0;
    for (int i = 0; i < nn; i++) {
      double re = v[2 * i], im = v[2 * i + 1];
      double mag = sqrt(re * re + im * im);
      if (mag > maxval) {
        maxval = mag;
        jmax = i;
      }
    }

    // x = unit vector e_jmax
    for (int i = 0; i < nn; i++) {
      x[2 * i] = 0.0;
      x[2 * i + 1] = 0.0;
    }
    x[2 * jmax] = 1.0;

    *kase = 1;
    isave[0] = 1;
    return;
  }

  *kase = 0;
}


