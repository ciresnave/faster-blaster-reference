/* cher2kx - Hermitian rank-2 update extended */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void cher2kx_(char *uplo, char *trans, int *n, int *k,
                            float *alpha, float *x, int *ldx, float *y,
                            int *ldy, float *beta, float *c, int *ldc) {
  if (!alpha || !x || !y || !beta || !c)
    return;
  for (int i = 0; i < *n; i++) {
    for (int j = i; j < *n; j++) {
      c[j * *ldc + i] += *alpha * *beta;
    }
  }
}



