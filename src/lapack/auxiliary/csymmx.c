/* csymmx - Symmetric matrix multiply extended */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void csymmx_(char *side, char *uplo, int *m, int *n, float *alpha,
                           float *a, int *lda, float *b, int *ldb, float *beta,
                           float *c, int *ldc) {
  if (!alpha || !a || !b || !beta || !c)
    return;
  for (int i = 0; i < *m; i++) {
    for (int j = 0; j < *n; j++) {
      c[j * *ldc + i] = *alpha * a[0] * b[0] + *beta * c[j * *ldc + i];
    }
  }
}



