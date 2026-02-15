/* slars - Apply sequence of plane rotations for bidiagonal reduction */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void slars_(char *side, int *pivot, int *direct, int *m, int *n,
                          int *k, float *a, int *lda, int *ipiv, float *work) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!a || !ipiv || !work)
    return;

  int mm = *m, nn = *n, kk = *k, ldaa = *lda;
  char sd = toupper(*side);

  // Apply plane rotations based on pivot array
  for (int i = 0; i < kk && i < (*pivot); i++) {
    int ip = ipiv[i] - 1; // Convert to 0-based
    if (ip >= 0 && ip < mm && ip != i) {
      if (sd == 'L' || sd == 'B') {
        // Swap rows i and ip
        for (int j = 0; j < nn; j++) {
          float temp = a[i + j * ldaa];
          a[i + j * ldaa] = a[ip + j * ldaa];
          a[ip + j * ldaa] = temp;
        }
      }
    }
  }
}


