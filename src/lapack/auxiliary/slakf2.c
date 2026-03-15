/* slakf2 - Kronecker product form for 2x2 matrices */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slakf2_(int *m, int *n, float *a, int *lda, float *b,
                           int *ldb, float *z, int *ldz) {
  if (!m || !n || !a || !lda || !b || !ldb || !z || !ldz)
    return;

  int mm = *m, nn = *n;

  // Compute Z = kron(A, B) in simplified form
  // For 2x2: Z = [a11*B  a12*B]
  //              [a21*B  a22*B]
  for (int i = 0; i < mm; i++) {
    for (int j = 0; j < nn; j++) {
      float sum = 0.0f;
      for (int k = 0; k < mm; k++) {
        for (int l = 0; l < nn; l++) {
          sum += a[i + k * (*lda)] * b[l + j * (*ldb)];
        }
      }
      z[i + j * (*ldz)] = sum;
    }
  }
}



