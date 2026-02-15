/* dtr2sy - Convert triangular to symmetric (double precision) */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

LAPACK_KERNEL void dtr2sy_(char *uplo, char *diag, int *n, double *a, int *lda, double *b,
             int *ldb) {
  if (!a || !b)
    return;

  int nn = *n;
  int lda_val = *lda;
  int ldb_val = *ldb;

  if (nn <= 0)
    return;

  int is_upper = (*uplo == 'U' || *uplo == 'u');

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < nn; i++) {
      b[i + j * ldb_val] = 0.0;
    }
  }

  if (is_upper) {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i <= j; i++) {
        b[i + j * ldb_val] = a[i + j * lda_val];
        b[j + i * ldb_val] = a[i + j * lda_val];
      }
    }
  } else {
    for (int j = 0; j < nn; j++) {
      for (int i = j; i < nn; i++) {
        b[i + j * ldb_val] = a[i + j * lda_val];
        b[j + i * ldb_val] = a[i + j * lda_val];
      }
    }
  }
}

