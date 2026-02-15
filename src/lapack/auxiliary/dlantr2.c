/**
 * @file dlantr2.c
 * @brief DLANTR2 - Triangular matrix norm (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX double dlantr2_(char *norm, char *uplo, char *diag, int *m, int *n, double *a,
                int *lda, double *work) {
  if (!a)
    return 0.0;
  if (*m == 0 || *n == 0)
    return 0.0;

  int mm = *m;
  int nn = *n;
  int unit = (*diag == 'U' || *diag == 'u');
  int upper = (*uplo == 'U' || *uplo == 'u');
  double value = 0.0;

  if (*norm == 'M' || *norm == 'm') {
    value = unit ? 1.0 : 0.0;
    if (upper) {
      for (int j = 0; j < nn; j++) {
        int iend = unit ? j : (j + 1);
        if (iend > mm)
          iend = mm;
        for (int i = 0; i < iend; i++) {
          double temp = fabs(a[i + j * (*lda)]);
          if (temp > value)
            value = temp;
        }
      }
    } else {
      for (int j = 0; j < nn; j++) {
        int istart = unit ? (j + 1) : j;
        for (int i = istart; i < mm; i++) {
          double temp = fabs(a[i + j * (*lda)]);
          if (temp > value)
            value = temp;
        }
      }
    }
  } else if (*norm == '1' || *norm == 'O' || *norm == 'o') {
    value = 0.0;
    if (upper) {
      for (int j = 0; j < nn; j++) {
        double sum = 0.0;
        int iend = (j < mm) ? j : mm;
        for (int i = 0; i < iend; i++) {
          sum += fabs(a[i + j * (*lda)]);
        }
        if (unit && j < mm)
          sum += 1.0;
        if (sum > value)
          value = sum;
      }
    } else {
      for (int j = 0; j < nn; j++) {
        double sum = unit && j < mm ? 1.0 : 0.0;
        for (int i = j + 1; i < mm; i++) {
          sum += fabs(a[i + j * (*lda)]);
        }
        if (!unit && j < mm)
          sum += fabs(a[j + j * (*lda)]);
        if (sum > value)
          value = sum;
      }
    }
  } else if (*norm == 'I' || *norm == 'i') {
    for (int i = 0; i < mm; i++)
      work[i] = 0.0;

    if (upper) {
      for (int j = 0; j < nn; j++) {
        int iend = (j < mm) ? j : mm;
        for (int i = 0; i < iend; i++) {
          work[i] += fabs(a[i + j * (*lda)]);
        }
        if (unit && j < mm)
          work[j] += 1.0;
      }
    } else {
      for (int j = 0; j < nn; j++) {
        if (unit && j < mm)
          work[j] += 1.0;
        for (int i = j + 1; i < mm; i++) {
          work[i] += fabs(a[i + j * (*lda)]);
        }
        if (!unit && j < mm)
          work[j] += fabs(a[j + j * (*lda)]);
      }
    }

    for (int i = 0; i < mm; i++) {
      if (work[i] > value)
        value = work[i];
    }
  }

  return value;
}


