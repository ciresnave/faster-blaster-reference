/* dlars - Apply row/column swaps for bidiagonal reduction */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dlars_(char *side, int *pivot, int *direct, int *m, int *n,
                          int *k, double *a, int *lda, int *ipiv,
                          double *work) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!a || !ipiv)
    return;

  int mm = *m, nn = *n, kk = *k, ldaa = *lda, piv = *pivot;
  char sd = toupper(*side);

  // Apply pivoting based on side
  for (int i = 0; i < kk && i < piv; i++) {
    int ip = ipiv[i] - 1; // Convert to 0-based
    if (ip >= 0 && ip != i) {
      if (sd == 'L' || sd == 'B') {
        // Swap rows i and ip
        if (ip < mm) {
          for (int j = 0; j < nn; j++) {
            double temp = a[i + j * ldaa];
            a[i + j * ldaa] = a[ip + j * ldaa];
            a[ip + j * ldaa] = temp;
          }
        }
      }
      if (sd == 'R' || sd == 'B') {
        // Swap columns i and ip
        if (ip < nn) {
          for (int j = 0; j < mm; j++) {
            double temp = a[j + i * ldaa];
            a[j + i * ldaa] = a[j + ip * ldaa];
            a[j + ip * ldaa] = temp;
          }
        }
      }
    }
  }
}


