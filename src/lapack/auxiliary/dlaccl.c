/* dlaccl - Double precision column scaling */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaccl_(int *m, int *n, double *a, int *lda, double *c) {
  int mm = *m, nn = *n, lda_val = *lda;

  for (int j = 0; j < nn; j++) {
    double scale = c[j];
    for (int i = 0; i < mm; i++) {
      a[i + j * lda_val] *= scale;
    }
  }
}



