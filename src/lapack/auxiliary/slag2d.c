/* slag2d */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slag2d_(int *m, int *n, float *sa, int *ldsa, double *a,
                           int *lda, int *info) {
  if (!sa || !a) {
    *info = -1;
    return;
  }
  *info = 0;
  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *m; i++) {
      a[j * *lda + i] = (double)sa[j * *ldsa + i];
    }
  }
}



