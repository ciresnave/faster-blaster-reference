/* dlakf2 - Kronecker product form (double) */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlakf2_(int *m, int *n, double *a, int *lda, double *b,
                           int *ldb, double *z, int *ldz) {
  if (!m || !n || !a || !lda || !b || !ldb || !z || !ldz)
    return;

  int mm = *m, nn = *n;

  for (int i = 0; i < mm; i++) {
    for (int j = 0; j < nn; j++) {
      double sum = 0.0;
      for (int k = 0; k < mm; k++) {
        for (int l = 0; l < nn; l++) {
          sum += a[i + k * (*lda)] * b[l + j * (*ldb)];
        }
      }
      z[i + j * (*ldz)] = sum;
    }
  }
}



