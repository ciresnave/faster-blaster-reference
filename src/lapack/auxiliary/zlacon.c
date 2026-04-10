/* zlacon - Complex 1-norm estimation (simplified variant) */
#include "blas_complex.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlacon_(int *n, double *v, double *x, double *est,
                           int *kase) {
    if (!n || !est || !kase)
        return;

    if (*n <= 0) {
        *est = 0.0;
        *kase = 0;
        return;
    }

    if (!v || !x)
        return;

    static int iter = 0;
    static double est_old = 0.0;

    int nn = *n;

    if (*kase == 0) {
        // Initialize
        *est = 0.0;
        for (int i = 0; i < nn; i++) {
            x[2 * i] = 1.0 / (double)nn;
            x[2 * i + 1] = 0.0;
        }
        *kase = 1;
        iter = 0;
        return;
    }

  if (*kase == 1) {
    // Compute 1-norm
    double sum = 0.0;
    for (int i = 0; i < nn; i++) {
      double re = v[2 * i], im = v[2 * i + 1];
      sum += sqrt(re * re + im * im);
    }
    *est = sum;

    if (iter > 0 && sum <= est_old) {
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
        x[2 * i] = 1.0;
        x[2 * i + 1] = 0.0;
      }
    }
    *kase = 2;
    iter++;
    return;
  }

  *kase = 0;
}
