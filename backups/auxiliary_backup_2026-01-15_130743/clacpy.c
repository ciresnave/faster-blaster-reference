/* Copy a general matrix */
#include "blas_complex.h"
#include <string.h>

LAPACK_AUX void clacpy_(char *uplo, int *m, int *n, float_complex *a,
                           int *lda, float_complex *b, int *ldb) {
  if (*uplo == 'U' || *uplo == 'u') {
    for (int j = 0; j < *n; j++)
      for (int i = 0; i < (j + 1 < *m ? j + 1 : *m); i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else if (*uplo == 'L' || *uplo == 'l') {
    for (int j = 0; j < *n; j++)
      for (int i = j; i < *m; i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else {
    memcpy(b, a, (*m) * (*n) * sizeof(float_complex));
  }
}
LAPACK_AUX void zlacpy_(char *uplo, int *m, int *n, double_complex *a,
                           int *lda, double_complex *b, int *ldb) {
  if (*uplo == 'U' || *uplo == 'u') {
    for (int j = 0; j < *n; j++)
      for (int i = 0; i < (j + 1 < *m ? j + 1 : *m); i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else if (*uplo == 'L' || *uplo == 'l') {
    for (int j = 0; j < *n; j++)
      for (int i = j; i < *m; i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else {
    memcpy(b, a, (*m) * (*n) * sizeof(double_complex));
  }
}
LAPACK_AUX void slacpy_(char *uplo, int *m, int *n, float *a, int *lda,
                           float *b, int *ldb) {
  if (*uplo == 'U' || *uplo == 'u') {
    for (int j = 0; j < *n; j++)
      for (int i = 0; i < (j + 1 < *m ? j + 1 : *m); i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else if (*uplo == 'L' || *uplo == 'l') {
    for (int j = 0; j < *n; j++)
      for (int i = j; i < *m; i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else {
    memcpy(b, a, (*m) * (*n) * sizeof(float));
  }
}
LAPACK_AUX void dlacpy_(char *uplo, int *m, int *n, double *a, int *lda,
                           double *b, int *ldb) {
  if (*uplo == 'U' || *uplo == 'u') {
    for (int j = 0; j < *n; j++)
      for (int i = 0; i < (j + 1 < *m ? j + 1 : *m); i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else if (*uplo == 'L' || *uplo == 'l') {
    for (int j = 0; j < *n; j++)
      for (int i = j; i < *m; i++)
        b[i + j * (*ldb)] = a[i + j * (*lda)];
  } else {
    memcpy(b, a, (*m) * (*n) * sizeof(double));
  }
}



