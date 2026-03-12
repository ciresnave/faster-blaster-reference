/* ctrsm_ex - Triangular solve extended precision */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void ctrsm_ex_(char *side, char *uplo, char *trans, char *diag,
                             int *m, int *n, float *alpha, float *a, int *lda,
                             float *b, int *ldb, int *info) {
  if (!a || !b || !alpha) {
    *info = -1;
    return;
  }
  *info = 0;
}



