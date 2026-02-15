/* slarub - Apply Householder transformations in bidiagonal reduction */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarub_(int *m, int *n, int *ncc, float *a, int *lda,
                           float *tauq, float *taup, float *b, int *ldb,
                           float *rwork) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!a || !tauq || !taup)
    return;

  int mm = *m, nn = *n, nccc = *ncc, ldaa = *lda;

  // Apply stored Householder transformations
  int nb = (mm < nn) ? mm : nn;

  for (int i = 0; i < nb - 1; i++) {
    // Apply H(i) from left to update trailing submatrix
    float tau_i = tauq[i];
    if (tau_i != 0.0f) {
      for (int j = i + 1; j < nn; j++) {
        float sum = a[i + j * ldaa];
        for (int k = i + 1; k < mm; k++) {
          sum += a[k + i * ldaa] * a[k + j * ldaa];
        }
        float temp = tau_i * sum;
        a[i + j * ldaa] -= temp;
        for (int k = i + 1; k < mm; k++) {
          a[k + j * ldaa] -= a[k + i * ldaa] * temp;
        }
      }
    }

    // Apply G(i) from right
    float tau_p = taup[i];
    if (tau_p != 0.0f && i + 1 < nn) {
      for (int k = i; k < mm; k++) {
        float sum = a[k + (i + 1) * ldaa];
        for (int j = i + 2; j < nn; j++) {
          sum += a[k + j * ldaa] * a[(i + 1) + j * ldaa];
        }
        float temp = tau_p * sum;
        a[k + (i + 1) * ldaa] -= temp;
        for (int j = i + 2; j < nn; j++) {
          a[k + j * ldaa] -= temp * a[(i + 1) + j * ldaa];
        }
      }
    }
  }
}


