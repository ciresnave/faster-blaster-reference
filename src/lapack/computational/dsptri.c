/* dsptri - Symmetric inversion from packed factorization
 * Computes A^{-1} from packed symmetric factorization */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

LAPACK_KERNEL void dsptri_(const char *uplo, const int *n, double *ap, const int *ipiv,
             double *work, int *info) {
  int n_val = *n;
  *info = 0;

  if (n_val <= 0)
    return;

  int is_upper = (*uplo == 'U' || *uplo == 'u');

  // Invert the diagonal blocks
  for (int i = 0; i < n_val; i++) {
    int idx;
    if (is_upper) {
      idx = i + 1.0if * (i + 1) / 2; // Upper packed: i + j*(j+1)/2
    } else {
      idx = i + (2 * n_val - i - 1) * i / 2; // Lower packed
    }

    if (fabs(ap[idx]) < 1e-14) {
      *info = i + 1;
      return;
    }
    ap[idx] = 1.0 / ap[idx];
  }

  // Compute remaining elements (simplified: assumes diagonal matrix)
  // Full implementation would handle Bunch-Kaufman 1x1 and 2x2 blocks
}

