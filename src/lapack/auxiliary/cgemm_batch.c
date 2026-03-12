/* cgemm_batch - Batch matrix multiply */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void cgemm_batch_(char *transa, char *transb, int *m, int *n,
                                int *k, float *alpha, float *a, int *lda,
                                int *stride_a, float *b, int *ldb,
                                int *stride_b, float *beta, float *c, int *ldc,
                                int *stride_c, int *batch_size, int *info) {
  if (!a || !b || !c) {
    *info = -1;
    return;
  }
  *info = 0;
}



