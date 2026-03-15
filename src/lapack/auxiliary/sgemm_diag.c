/* sgemm_diag */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sgemm_diag_(char *transa, char *transb, int *m, int *n,
                               int *k, float *alpha, float *a, int *lda,
                               float *b, int *ldb, float *beta, float *c,
                               int *ldc) {
  if (!a || !b || !c || !alpha || !beta)
    return;
}



