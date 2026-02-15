/**
 * @file dlangg.c
 * @brief DLANGG - Compute norm of general banded matrix (double)
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX
double dlangg_(const char *norm, const int *m, const int *n, const int *kl,
               const int *ku, const double *ab, const int *ldab, double *work) {
  if (*m == 0 || *n == 0)
    return 0.0;

  double value = 0.0;
  int mm = *m;
  int nn = *n;
  int k_l = *kl;
  int k_u = *ku;

  if (*norm == 'M' || *norm == 'm') {
    for (int j = 0; j < nn; j++) {
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      for (int i = i_start; i <= i_end; i++) {
        int idx = k_u + i - j + j * (*ldab);
        double temp = fabs(ab[idx]);
        if (temp > value)
          value = temp;
      }
    }
  } else if (*norm == '1' || *norm == 'O' || *norm == 'o') {
    for (int j = 0; j < nn; j++) {
      double sum = 0.0;
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      for (int i = i_start; i <= i_end; i++) {
        int idx = k_u + i - j + j * (*ldab);
        sum += fabs(ab[idx]);
      }
      if (sum > value)
        value = sum;
    }
  } else if (*norm == 'I' || *norm == 'i') {
    for (int i = 0; i < mm; i++)
      work[i] = 0.0;
    for (int j = 0; j < nn; j++) {
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      for (int i = i_start; i <= i_end; i++) {
        int idx = k_u + i - j + j * (*ldab);
        work[i] += fabs(ab[idx]);
      }
    }
    for (int i = 0; i < mm; i++) {
      if (work[i] > value)
        value = work[i];
    }
  } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' || *norm == 'e') {
    double scale = 0.0;
    double sum = 1.0;
    for (int j = 0; j < nn; j++) {
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      int count = i_end - i_start + 1;
      if (count > 0) {
        int idx = k_u + i_start - j + j * (*ldab);
        dlassq_(&count, &ab[idx], &(int){1}, &scale, &sum);
      }
    }
    value = scale * sqrt(sum);
  }

  return value;
}


