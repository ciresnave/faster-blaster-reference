/* zlansy - Compute norm of complex symmetric matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX double zlansy_(char *norm, char *uplo, int *n, double *a, int *lda,
               double *work) {
  if (!norm || !uplo || !n || !a || !lda)
    return 0.0;

  int nn = *n, ld = *lda;
  char ntype = *norm;
  char ul = *uplo;
  int upper = (ul == 'U' || ul == 'u');
  double value = 0.0;

  if (ntype == 'M' || ntype == 'm') {
    // Max absolute value
    if (upper) {
      for (int j = 0; j < nn; j++) {
        for (int i = 0; i <= j; i++) {
          int idx = 2 * (i + j * ld);
          double re = a[idx], im = a[idx + 1];
          double mag = sqrt(re * re + im * im);
          if (mag > value)
            value = mag;
        }
      }
    } else {
      for (int j = 0; j < nn; j++) {
        for (int i = j; i < nn; i++) {
          int idx = 2 * (i + j * ld);
          double re = a[idx], im = a[idx + 1];
          double mag = sqrt(re * re + im * im);
          if (mag > value)
            value = mag;
        }
      }
    }
  } else if (ntype == 'I' || ntype == 'i' || ntype == 'O' || ntype == 'o' ||
             ntype == '1') {
    // 1-norm or inf-norm (same for symmetric)
    if (work) {
      for (int i = 0; i < nn; i++)
        work[i] = 0.0;
    }

    if (upper) {
      for (int j = 0; j < nn; j++) {
        double sum = 0.0;
        for (int i = 0; i < j; i++) {
          int idx = 2 * (i + j * ld);
          double re = a[idx], im = a[idx + 1];
          double mag = sqrt(re * re + im * im);
          if (work)
            work[i] += mag;
          sum += mag;
        }
        int idx = 2 * (j + j * ld);
        double re = a[idx], im = a[idx + 1];
        if (work)
          work[j] = sum + sqrt(re * re + im * im);
      }
    } else {
      for (int j = 0; j < nn; j++) {
        int idx = 2 * (j + j * ld);
        double re = a[idx], im = a[idx + 1];
        double sum = sqrt(re * re + im * im);
        for (int i = j + 1; i < nn; i++) {
          idx = 2 * (i + j * ld);
          re = a[idx];
          im = a[idx + 1];
          double mag = sqrt(re * re + im * im);
          if (work)
            work[i] += mag;
          sum += mag;
        }
        if (work)
          work[j] += sum;
      }
    }

    if (work) {
      for (int i = 0; i < nn; i++) {
        if (work[i] > value)
          value = work[i];
      }
    }
  } else if (ntype == 'F' || ntype == 'f' || ntype == 'E' || ntype == 'e') {
    // Frobenius norm
    double scale = 0.0, ssq = 1.0;

    if (upper) {
      for (int j = 0; j < nn; j++) {
        // Diagonal
        int idx = 2 * (j + j * ld);
        double re = a[idx], im = a[idx + 1];
        if (re != 0.0) {
          double abs_val = fabs(re);
          if (scale < abs_val) {
            double ratio = scale / abs_val;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = abs_val;
          } else {
            double ratio = abs_val / scale;
            ssq += ratio * ratio;
          }
        }
        if (im != 0.0) {
          double abs_val = fabs(im);
          if (scale < abs_val) {
            double ratio = scale / abs_val;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = abs_val;
          } else {
            double ratio = abs_val / scale;
            ssq += ratio * ratio;
          }
        }
        // Off-diagonal (count twice)
        for (int i = 0; i < j; i++) {
          idx = 2 * (i + j * ld);
          re = a[idx];
          im = a[idx + 1];
          for (int k = 0; k < 2; k++) { // Count twice
            if (re != 0.0) {
              double abs_val = fabs(re);
              if (scale < abs_val) {
                double ratio = scale / abs_val;
                ssq = 1.0 + ssq * ratio * ratio;
                scale = abs_val;
              } else {
                double ratio = abs_val / scale;
                ssq += ratio * ratio;
              }
            }
            if (im != 0.0) {
              double abs_val = fabs(im);
              if (scale < abs_val) {
                double ratio = scale / abs_val;
                ssq = 1.0 + ssq * ratio * ratio;
                scale = abs_val;
              } else {
                double ratio = abs_val / scale;
                ssq += ratio * ratio;
              }
            }
            if (k == 0)
              break;
          }
        }
      }
    } else {
      for (int j = 0; j < nn; j++) {
        int idx = 2 * (j + j * ld);
        double re = a[idx], im = a[idx + 1];
        if (re != 0.0) {
          double abs_val = fabs(re);
          if (scale < abs_val) {
            double ratio = scale / abs_val;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = abs_val;
          } else {
            double ratio = abs_val / scale;
            ssq += ratio * ratio;
          }
        }
        if (im != 0.0) {
          double abs_val = fabs(im);
          if (scale < abs_val) {
            double ratio = scale / abs_val;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = abs_val;
          } else {
            double ratio = abs_val / scale;
            ssq += ratio * ratio;
          }
        }
        for (int i = j + 1; i < nn; i++) {
          idx = 2 * (i + j * ld);
          re = a[idx];
          im = a[idx + 1];
          for (int k = 0; k < 2; k++) {
            if (re != 0.0) {
              double abs_val = fabs(re);
              if (scale < abs_val) {
                double ratio = scale / abs_val;
                ssq = 1.0 + ssq * ratio * ratio;
                scale = abs_val;
              } else {
                double ratio = abs_val / scale;
                ssq += ratio * ratio;
              }
            }
            if (im != 0.0) {
              double abs_val = fabs(im);
              if (scale < abs_val) {
                double ratio = scale / abs_val;
                ssq = 1.0 + ssq * ratio * ratio;
                scale = abs_val;
              } else {
                double ratio = abs_val / scale;
                ssq += ratio * ratio;
              }
            }
            if (k == 0)
              break;
          }
        }
      }
    }
    value = scale * sqrt(ssq);
  }

  return value;
}


