/**
 * @file slantr2.c
 * @brief SLANTR2 - Compute norm of triangular matrix (variant)
 * Similar to SLANTR but with improved algorithm
 */

#include <math.h>

LAPACK_AUX
float slantr2_(char *norm, char *uplo, char *diag, int *m, int *n, float *a,
               int *lda, float *work) {
  if (!a)
    return 0.0f;
  if (*m == 0 || *n == 0)
    return 0.0f;

  int mm = *m;
  int nn = *n;
  int unit = (*diag == 'U' || *diag == 'u');
  int upper = (*uplo == 'U' || *uplo == 'u');
  float value = 0.0f;

  if (*norm == 'M' || *norm == 'm') { // Max absolute value
    if (unit) {
      value = 1.0f;
      if (upper) {
        for (int j = 0; j < nn; j++) {
          for (int i = 0; i < j && i < mm; i++) {
            float temp = fabsf(a[i + j * (*lda)]);
            if (temp > value)
              value = temp;
          }
        }
      } else {
        for (int j = 0; j < nn; j++) {
          for (int i = j + 1; i < mm; i++) {
            float temp = fabsf(a[i + j * (*lda)]);
            if (temp > value)
              value = temp;
          }
        }
      }
    } else {
      value = 0.0f;
      if (upper) {
        for (int j = 0; j < nn; j++) {
          for (int i = 0; i <= j && i < mm; i++) {
            float temp = fabsf(a[i + j * (*lda)]);
            if (temp > value)
              value = temp;
          }
        }
      } else {
        for (int j = 0; j < nn; j++) {
          for (int i = j; i < mm; i++) {
            float temp = fabsf(a[i + j * (*lda)]);
            if (temp > value)
              value = temp;
          }
        }
      }
    }
  } else if (*norm == 'O' || *norm == 'o' || *norm == '1') { // 1-norm
    value = 0.0f;
    if (upper) {
      for (int j = 0; j < nn; j++) {
        float sum = 0.0f;
        for (int i = 0; i <= j && i < mm; i++) {
          sum += (unit && i == j) ? 1.0f : fabsf(a[i + j * (*lda)]);
        }
        if (sum > value)
          value = sum;
      }
    } else {
      for (int j = 0; j < nn; j++) {
        float sum = 0.0f;
        for (int i = j; i < mm; i++) {
          sum += (unit && i == j) ? 1.0f : fabsf(a[i + j * (*lda)]);
        }
        if (sum > value)
          value = sum;
      }
    }
  } else if (*norm == 'I' || *norm == 'i') { // Inf-norm
    for (int i = 0; i < mm; i++)
      work[i] = 0.0f;

    if (upper) {
      for (int j = 0; j < nn; j++) {
        for (int i = 0; i <= j && i < mm; i++) {
          work[i] += (unit && i == j) ? 1.0f : fabsf(a[i + j * (*lda)]);
        }
      }
    } else {
      for (int j = 0; j < nn; j++) {
        for (int i = j; i < mm; i++) {
          work[i] += (unit && i == j) ? 1.0f : fabsf(a[i + j * (*lda)]);
        }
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

    if (upper) {
      for (int j = 0; j < nn; j++) {
        int count = (j < mm) ? j : mm;
        if (!unit && count >= 0) {
          count++;
          slassq_(&count, &a[j * (*lda)], &(int){1}, &scale, &sum);
        } else if (count > 0) {
          slassq_(&count, &a[j * (*lda)], &(int){1}, &scale, &sum);
          sum += 1.0f; // Unit diagonal
        }
      }
    } else {
      if (unit)
        sum = (float)((mm < nn) ? mm : nn);
      for (int j = 0; j < nn; j++) {
        if (j + 1 < mm) {
          int count = mm - j - 1;
          slassq_(&count, &a[(j + 1) + j * (*lda)], &(int){1}, &scale, &sum);
        }
      }
    }
    value = scale * sqrtf(sum);
  }

  return value;
}


