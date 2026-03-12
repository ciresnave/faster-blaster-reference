/* dlag2s - Convert double to single precision matrix */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlag2s_(int *m, int *n, double *a, int *lda, float *sa,
                           int *ldsa, int *info) {
  if (!a || !sa) {
    *info = -1;
    return;
  }
  *info = 0;
  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *m; i++) {
      sa[j * *ldsa + i] = (float)a[j * *lda + i];
    }
  }
}



