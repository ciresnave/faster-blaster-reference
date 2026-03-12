/* sconst - Generate constant matrix */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sconst_(int *n, float *val, float *a, int *lda) {
  int lda_val = *lda;
  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *n; i++) {
      a[i + j * lda_val] = *val;
    }
  }
}



