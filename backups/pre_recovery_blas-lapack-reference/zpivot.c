#include "blas_complex.h"
/* zpivot - Apply pivot permutations to double_complex matrix */ void
LAPACK_AUX
zpivot_(int *n, double *a, int *lda, int *ipiv) {
  if (!a || !ipiv)
    return;
  if (*n <= 0)
    return;
  int nn = *n,
      ldaa = *lda; // Apply row interchanges     for (int i = 0; i < nn; i++) {
                   // int ip = ipiv[i] - 1;  // Convert to 0-based         if
                   // (ip != i && ip >= 0 && ip < nn) {             // Swap rows
                   // i and ip             for (int j = 0; j < nn; j++) { int
                   // idx1 = 2*(i + j*ldaa);                 int idx2 = 2*(ip +
                   // j*ldaa);                 double temp_r = a[idx1]; double
                   // temp_i = a[idx1+1];                 a[idx1] = a[idx2];
                   // a[idx1+1] = a[idx2+1];                 a[idx2] = temp_r;
                   // a[idx2+1] = temp_i;             }         }     } }



