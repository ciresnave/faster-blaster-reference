/* dconst - Fill double precision matrix with constant value */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dconst_(int *n, double *val, double *a, int *lda) {
  int nn = *n, lda_val = *lda;
  double value = *val;

  if (nn <= 0)
    return;

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < nn; i++) {
      a[i + j * lda_val] = value;
    }
  }
}



