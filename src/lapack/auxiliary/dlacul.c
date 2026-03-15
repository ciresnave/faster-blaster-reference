/* dlacul - Double precision row scaling */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlacul_(int *m, int *n, double *a, int *lda, double *r) {
  int mm = *m, nn = *n, lda_val = *lda;

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      a[i + j * lda_val] *= r[i];
    }
  }
}



