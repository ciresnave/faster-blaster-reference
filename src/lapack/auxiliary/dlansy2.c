/* dlansy2 - Compute norm symmetric matrix */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlansy2_(char *norm, char *uplo, int *n, double *a, int *lda,
                            double *work) {
  if (!a)
    return;
  double result = 0.0;
  for (int i = 0; i < *n; i++) {
    result += a[i * *lda + i] * a[i * *lda + i];
  }
}



