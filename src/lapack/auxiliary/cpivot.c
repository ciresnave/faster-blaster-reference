/* cpivot - Apply pivot permutation to vector */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void cpivot_(char *direct, char *pivoting, int *m, int *n,
                           float *a, int *lda, int *ipiv) {
  if (!a || !ipiv)
    return;
  int i, k;
  for (i = 0; i < *m; i++) {
    k = ipiv[i];
    if (k != i) {
      for (int j = 0; j < *n; j++) {
        float temp = a[i * *lda + j];
        a[i * *lda + j] = a[k * *lda + j];
        a[k * *lda + j] = temp;
      }
    }
  }
}


