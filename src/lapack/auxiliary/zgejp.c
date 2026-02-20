/* zgejp - Apply Jacobi pivot permutation */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zgejp_(int *m, int *n, double *a, int *lda, int *ipiv,
                          int *info) {
  if (!m || !n || !a || !lda || !ipiv || !info) {
    if (info)
      *info = -1;
    return;
  }

  int mm = *m, nn = *n, ld = *lda;
  *info = 0;

  // Apply column permutations specified in ipiv
  // ipiv[j] indicates column j should be swapped with column ipiv[j]
  for (int j = 0; j < nn; j++) {
    int jp = ipiv[j] - 1; // FORTRAN to C indexing
    if (jp < 0 || jp >= nn)
      continue;

    if (jp != j) {
      // Swap columns j and jp
      for (int i = 0; i < mm; i++) {
        int idx_j = 2 * (i + j * ld);
        int idx_jp = 2 * (i + jp * ld);

        double temp_re = a[idx_j];
        double temp_im = a[idx_j + 1];
        a[idx_j] = a[idx_jp];
        a[idx_j + 1] = a[idx_jp + 1];
        a[idx_jp] = temp_re;
        a[idx_jp + 1] = temp_im;
      }
    }
  }
}


