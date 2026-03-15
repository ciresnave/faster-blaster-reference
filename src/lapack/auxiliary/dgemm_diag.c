/* dgemm_diag - Matrix multiply with diagonal scaling */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dgemm_diag_(char *transa, char *transb, int *m, int *n,
                               int *k, double *alpha, double *a, int *lda,
                               double *b, int *ldb, double *beta, double *c,
                               int *ldc) {
  if (!a || !b || !c || !alpha || !beta)
    return;
  for (int i = 0; i < *m; i++) {
    for (int j = 0; j < *n; j++) {
      c[j * *ldc + i] = *alpha * *beta;
    }
  }
}



