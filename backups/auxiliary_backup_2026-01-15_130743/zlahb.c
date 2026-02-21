#include "blas_complex.h"
/* zlahb - Prepare Hermitian band matrix (double_complex) */ void
LAPACK_AUX
zlahb_(int *n, int *kd, double *ab, int *ldab) {
  if (!n || !kd || !ab || !ldab)
    return;
  int nn = *n, bandwidth = *kd,
      ld = *ldab; // Hermitian band: diagonal must be real     for (int j = 0; j
                  // < nn; j++) {         int idx_diag = 2 * (bandwidth + j *
                  // ld);         ab[idx_diag+1] = 0.0;  // Imaginary part = 0
                  // } }



