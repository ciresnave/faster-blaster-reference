/* zlacpy */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlacpy_(char *uplo, int *m, int *n, float *a, int *lda,
                           float *b, int *ldb) {
  if (!a || !b)
    return;
  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *m; i++) {
      b[j * *ldb + i] = a[j * *lda + i];
    }
  }
}


