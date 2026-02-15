/* zlange - Compute norm of complex general matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX double zlange_(char *norm, int *m, int *n, double *a, int *lda, double *work) {
  if (!norm || !m || !n || !a || !lda)
    return 0.0;

  int mm = *m, nn = *n, ld = *lda;
  char ntype = *norm;
  double value = 0.0;

  if (ntype == 'M' || ntype == 'm') {
    // Max absolute value
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + j * ld);
        double re = a[idx], im = a[idx + 1];
        double mag = sqrt(re * re + im * im);
        if (mag > value)
          value = mag;
      }
    }
  } else if (ntype == 'O' || ntype == 'o' || ntype == '1') {
    // 1-norm (max column sum)
    for (int j = 0; j < nn; j++) {
      double sum = 0.0;
      for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + j * ld);
        double re = a[idx], im = a[idx + 1];
        sum += sqrt(re * re + im * im);
      }
      if (sum > value)
        value = sum;
    }
  } else if (ntype == 'I' || ntype == 'i') {
    // Infinity norm (max row sum)
    if (work) {
      for (int i = 0; i < mm; i++)
        work[i] = 0.0;
    }
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + j * ld);
        double re = a[idx], im = a[idx + 1];
        double mag = sqrt(re * re + im * im);
        if (work)
          work[i] += mag;
      }
    }
    if (work) {
      for (int i = 0; i < mm; i++) {
        if (work[i] > value)
          value = work[i];
      }
    }
  } else if (ntype == 'F' || ntype == 'f' || ntype == 'E' || ntype == 'e') {
    // Frobenius norm
    double scale = 0.0, ssq = 1.0;
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + j * ld);
        double re = a[idx], im = a[idx + 1];
        if (re != 0.0) {
          double abs_re = fabs(re);
          if (scale < abs_re) {
            double ratio = scale / abs_re;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = abs_re;
          } else {
            double ratio = abs_re / scale;
            ssq += ratio * ratio;
          }
        }
        if (im != 0.0) {
          double abs_im = fabs(im);
          if (scale < abs_im) {
            double ratio = scale / abs_im;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = abs_im;
          } else {
            double ratio = abs_im / scale;
            ssq += ratio * ratio;
          }
        }
      }
    }
    value = scale * sqrt(ssq);
  }

  return value;
}


