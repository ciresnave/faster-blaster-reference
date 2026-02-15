/* dlarlk - Complete LU factorization with rank-k update: A := A - L*U */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarlk_(int *n, int *k, double *a, int *lda, double *l,
                           int *ldl, double *u, int *ldu, double *tau,
                           double *c, double *s, double *work) {
  if (*n <= 0)
    return;
  if (!a || !l || !u)
    return;

  int nn = *n, kk = *k, ldaa = *lda, ldll = *ldl, lduu = *ldu;

  // Update A with rank-k correction: A := A - L*U
  for (int j = 0; j < nn && j < kk; j++) {
    for (int i = 0; i < nn && i < kk; i++) {
      double sum = 0.0;
      for (int p = 0; p < kk; p++) {
        sum += l[i + p * ldll] * u[p + j * lduu];
      }
      a[i + j * ldaa] -= sum;
    }
  }
}


