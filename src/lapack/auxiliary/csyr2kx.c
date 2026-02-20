/* csyr2kx - Symmetric rank-2 update extended */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void csyr2kx_(char *uplo, char *trans, int *n, int *k,
                            float *alpha, float *a, int *lda, float *b,
                            int *ldb, float *beta, float *c, int *ldc) {
  if (!alpha || !a || !b || !beta || !c)
    return;
  for (int i = 0; i < *n; i++) {
    for (int j = i; j < *n; j++) {
      c[j * *ldc + i] += *alpha * *beta;
    }
  }
}


