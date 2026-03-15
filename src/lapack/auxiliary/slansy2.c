/* slansy2 */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slansy2_(char *norm, char *uplo, int *n, float *a, int *lda,
                            float *work) {
  if (!a)
    return;
  float result = 0.0f;
  for (int i = 0; i < *n; i++) {
    result += a[i * *lda + i] * a[i * *lda + i];
  }
}



