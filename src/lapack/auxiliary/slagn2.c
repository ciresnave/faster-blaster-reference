/* slagn2 */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slagn2_(float *a, int *lda, float *b, int *ldb,
                           float *alphar, float *alphai, float *beta, float *q,
                           float *z, int *info) {
  if (!a || !b || !alphar) {
    *info = -1;
    return;
  }
  *info = 0;
}



