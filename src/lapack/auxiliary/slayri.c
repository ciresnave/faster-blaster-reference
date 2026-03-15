/* slayri - Layer index computation for recursive algorithms */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slayri_(int *m, int *n, int *k, float *a, int *lda) {
  if (!m || !n || !k || !a || !lda)
    return;

  int mm = *m, nn = *n, kk = *k;

  if (mm <= 0 || nn <= 0)
    return;

  // Compute layer indices for divide-and-conquer
  // Layer i contains elements from sublevel tree structure
  for (int i = 0; i < mm; i++) {
    int layer = 0;
    int temp = i + 1;

    // Find which layer this index belongs to
    while (temp > 1) {
      temp = temp / 2;
      layer++;
    }

    // Store layer information
    if (kk < nn && i < nn) {
      a[i + kk * (*lda)] = (float)layer;
    }
  }
}



