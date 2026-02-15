/**
 * @file slangg.c
 * @brief SLANGG - Compute norm of general banded matrix
 * norm: 'M'=max, '1'=1-norm, 'I'=inf-norm, 'F'=Frobenius
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX
float slangg_(const char *norm, const int *m, const int *n, const int *kl,
              const int *ku, const float *ab, const int *ldab, float *work) {
  if (*m == 0 || *n == 0)
    return 0.0f;

  float value = 0.0f;
  int mm = *m;
  int nn = *n;
  int k_l = *kl;
  int k_u = *ku;

  if (*norm == 'M' || *norm == 'm') { // Max absolute value
    for (int j = 0; j < nn; j++) {
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      for (int i = i_start; i <= i_end; i++) {
        int idx = k_u + i - j + j * (*ldab);
        float temp = fabsf(ab[idx]);
        if (temp > value)
          value = temp;
      }
    }
  } else if (*norm == '1' || *norm == 'O' || *norm == 'o') { // 1-norm
    for (int j = 0; j < nn; j++) {
      float sum = 0.0f;
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      for (int i = i_start; i <= i_end; i++) {
        int idx = k_u + i - j + j * (*ldab);
        sum += fabsf(ab[idx]);
      }
      if (sum > value)
        value = sum;
    }
  } else if (*norm == 'I' || *norm == 'i') { // Inf-norm
    for (int i = 0; i < mm; i++)
      work[i] = 0.0f;
    for (int j = 0; j < nn; j++) {
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      for (int i = i_start; i <= i_end; i++) {
        int idx = k_u + i - j + j * (*ldab);
        work[i] += fabsf(ab[idx]);
      }
    }
    for (int i = 0; i < mm; i++) {
      if (work[i] > value)
        value = work[i];
    }
  } else if (*norm == 'F' || *norm == 'f' || *norm == 'E' ||
             *norm == 'e') { // Frobenius
    float scale = 0.0f;
    float sum = 1.0f;
    for (int j = 0; j < nn; j++) {
      int i_start = (j > k_u) ? (j - k_u) : 0;
      int i_end = ((j + k_l) < mm) ? (j + k_l) : (mm - 1);
      int count = i_end - i_start + 1;
      if (count > 0) {
        int idx = k_u + i_start - j + j * (*ldab);
        slassq_(&count, &ab[idx], &(int){1}, &scale, &sum);
      }
    }
    value = scale * sqrtf(sum);
  }

  return value;
}


