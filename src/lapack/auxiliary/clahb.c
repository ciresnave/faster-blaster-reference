/* clahb - Prepare Hermitian band matrix */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clahb_(int *n, int *kd, float *ab, int *ldab) {
  if (!n || !kd || !ab || !ldab)
    return;

  int nn = *n, bandwidth = *kd, ld = *ldab;

  // Ensure diagonal is real (Hermitian property)
  for (int j = 0; j < nn; j++) {
    // Diagonal stored at row kd in band format
    int idx_diag = 2 * (bandwidth + j * ld);
    ab[idx_diag + 1] = 0.0f; // Set imaginary part to zero
  }
}


