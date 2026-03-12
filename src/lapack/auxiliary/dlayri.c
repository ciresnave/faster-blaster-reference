/* dlayri - Layer index computation (double) */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlayri_(int *m, int *n, int *k, double *a, int *lda) {
  if (!m || !n || !k || !a || !lda)
    return;

  int mm = *m, nn = *n, kk = *k;

  if (mm <= 0 || nn <= 0)
    return;

  for (int i = 0; i < mm; i++) {
    int layer = 0;
    int temp = i + 1;

    while (temp > 1) {
      temp = temp / 2;
      layer++;
    }

    if (kk < nn && i < nn) {
      a[i + kk * (*lda)] = (double)layer;
    }
  }
}



