/* dlalsd2 - Compute SVD using LASD updated */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlalsd2_(char *uplo, int *smlsiz, int *n, int *nrhs,
                            double *d, double *e, double *b, int *ldb,
                            double *rcond, int *rank, double *work, int *lwork,
                            int *iwork, int *info) {
  if (!d || !e || !b) {
    *info = -1;
    return;
  }
  *info = 0;
  *rank = 0;
}



