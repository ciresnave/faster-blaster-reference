/* dlagn2 - Compute generalized eigenvalue in normalized form */
#include "blas_complex.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlagn2_(double *a, int *lda, double *b, int *ldb,
                           double *alphar, double *alphai, double *beta,
                           int *info) {
    if (!a || !b || !lda || !ldb || !alphar || !alphai || !beta || !info) {
        if (info) {
            *info = -1;
        }
        return;
    }

  int lda_val = *lda, ldb_val = *ldb;
  *info = 0;

  // Solve generalized eigenvalue problem for 2x2 matrices A and B
  // Find eigenvalues lambda such that det(A - lambda*B) = 0
  // Return as (alphar + i*alphai) / beta

  double a11 = a[0], a12 = a[lda_val], a21 = a[1], a22 = a[1 + lda_val];
  double b11 = b[0], b12 = b[ldb_val], b21 = b[1], b22 = b[1 + ldb_val];

  // Check for singular B
  double b_det = b11 * b22 - b12 * b21;

  if (fabs(b_det) < 1e-14) {
    // B is singular, use simple approach
    *alphar = a11;
    *alphai = 0.0;
    *beta = b11;
    if (fabs(*beta) < 1e-14) {
      *beta = 1.0;
      *alphar = 0.0;
    }
    return;
  }

  // Compute inv(B) * A
  double inv_b_det = 1.0 / b_det;
  double binv_a11 = inv_b_det * (b22 * a11 - b12 * a21);
  double binv_a12 = inv_b_det * (b22 * a12 - b12 * a22);
  double binv_a21 = inv_b_det * (-b21 * a11 + b11 * a21);
  double binv_a22 = inv_b_det * (-b21 * a12 + b11 * a22);

  // Eigenvalues of inv(B)*A
  double trace = binv_a11 + binv_a22;
  double det = binv_a11 * binv_a22 - binv_a12 * binv_a21;
  double disc = trace * trace / 4.0 - det;

  if (disc >= 0.0) {
    // Real eigenvalues
    double sqrt_disc = sqrt(disc);
    *alphar = trace / 2.0 + sqrt_disc;
    *alphai = 0.0;
    *beta = 1.0;
  } else {
    // Complex eigenvalues
    *alphar = trace / 2.0;
    *alphai = sqrt(-disc);
    *beta = 1.0;
  }
}
