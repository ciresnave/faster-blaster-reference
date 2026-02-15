/* slarlk - Complete LU factorization with rank-k update: A := A - L*U */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarlk_(int *n, int *k, float *a, int *lda, float *l,
                           int *ldl, float *u, int *ldu, float *tau, float *c,
                           float *s, float *work) {
  if (*n <= 0)
    return;
  if (!a || !l || !u)
    return;

  int nn = *n, kk = *k, ldaa = *lda, ldll = *ldl, lduu = *ldu;

  // Update A with rank-k correction: A := A - L*U
  for (int j = 0; j < nn && j < kk; j++) {
    for (int i = 0; i < nn && i < kk; i++) {
      float sum = 0.0f;
      for (int p = 0; p < kk; p++) {
        sum += l[i + p * ldll] * u[p + j * lduu];
      }
      a[i + j * ldaa] -= sum;
    }
  }
}


