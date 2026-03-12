/* slalsd2 */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slalsd2_(char *uplo, int *smlsiz, int *n, int *nrhs,
                            float *d, float *e, float *b, int *ldb,
                            float *rcond, int *rank, float *work, int *lwork,
                            int *iwork, int *info) {
  if (!d || !e || !b) {
    *info = -1;
    return;
  }
  *info = 0;
  *rank = 0;
}



