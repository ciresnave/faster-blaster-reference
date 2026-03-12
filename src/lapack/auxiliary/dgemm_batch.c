/* dgemm_batch - Batch matrix multiply double */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dgemm_batch_(char *transa, char *transb, int *m, int *n,
                                int *k, double *alpha, double *a, int *lda,
                                int *stride_a, double *b, int *ldb,
                                int *stride_b, double *beta, double *c,
                                int *ldc, int *stride_c, int *batch_size,
                                int *info) {
  if (!a || !b || !c) {
    *info = -1;
    return;
  }
  *info = 0;
}



