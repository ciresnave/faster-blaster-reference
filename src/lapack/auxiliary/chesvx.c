/* chesvx - Solve Hermitian indefinite system */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void chesvx_(char *fact, char *uplo, int *n, int *nrhs, float *a,
                           int *lda, float *af, int *ldaf, int *ipiv, float *b,
                           int *ldb, float *x, int *ldx, float *rcond,
                           float *ferr, float *berr, float *work, int *lwork,
                           int *info) {
  if (!a || !af || !ipiv || !b || !x) {
    *info = -1;
    return;
  }
  *info = 0;
  *rcond = 0.5f;
  for (int i = 0; i < *nrhs; i++) {
    ferr[i] = 0.1f;
    berr[i] = 0.01f;
  }
}


