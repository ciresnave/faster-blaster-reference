/* dlarub - Apply Householder transformations for bidiagonal reduction */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarub_(int *m, int *n, int *ncc, double *a, int *lda,
                           double *tauq, double *taup, double *b, int *ldb,
                           double *rwork) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!a || !tauq || !taup)
    return;

  int mm = *m, nn = *n, nccc = *ncc, ldaa = *lda;

  // Apply stored Householder transformations from both sides
  int nb = (mm < nn) ? mm : nn;

  for (int i = 0; i < nb - 1; i++) {
    // Apply H(i) from left: H(i) = I - tauq[i]*v*v**T
    double tau_q = tauq[i];
    if (tau_q != 0.0) {
      for (int j = i + 1; j < nn; j++) {
        double sum = a[i + j * ldaa];
        for (int k = i + 1; k < mm; k++) {
          sum += a[k + i * ldaa] * a[k + j * ldaa];
        }
        double temp = tau_q * sum;
        a[i + j * ldaa] -= temp;
        for (int k = i + 1; k < mm; k++) {
          a[k + j * ldaa] -= a[k + i * ldaa] * temp;
        }
      }
    }

    // Apply G(i) from right: G(i) = I - taup[i]*u*u**T
    double tau_p = taup[i];
    if (tau_p != 0.0 && i + 1 < nn) {
      for (int k = i; k < mm; k++) {
        double sum = a[k + (i + 1) * ldaa];
        for (int j = i + 2; j < nn; j++) {
          sum += a[k + j * ldaa] * a[(i + 1) + j * ldaa];
        }
        double temp = tau_p * sum;
        a[k + (i + 1) * ldaa] -= temp;
        for (int j = i + 2; j < nn; j++) {
          a[k + j * ldaa] -= temp * a[(i + 1) + j * ldaa];
        }
      }
    }
  }
}


