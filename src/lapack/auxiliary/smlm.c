/* smlm - Single precision matrix multiply C := A*B */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void smlm_(int *m, int *n, int *k, float *a, int *lda, float *b,
                         int *ldb, float *c, int *ldc) {
  if (*m <= 0 || *n <= 0 || *k <= 0)
    return;
  if (!a || !b || !c)
    return;

  int mm = *m, nn = *n, kk = *k;
  int ldaa = *lda, ldbb = *ldb, ldcc = *ldc;

  // C := A*B
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      float sum = 0.0f;
      for (int l = 0; l < kk; l++) {
        sum += a[i + l * ldaa] * b[l + j * ldbb];
      }
      c[i + j * ldcc] = sum;
    }
  }
}


