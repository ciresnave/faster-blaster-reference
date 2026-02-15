/* sarno - Arnoldi process norm computation (float)
 * Computes matrix norm for Arnoldi iteration convergence testing */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern float slange_(char *, int *, int *, float *, int *, float *);

LAPACK_KERNEL void sarno_(int *n, float *a, int *lda, float *arn, float *arnorm, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*n < 0) {
    *info = -1;
    return;
  }
  if (*lda < *n) {
    *info = -3;
    return;
  }

  if (*n == 0) {
    *arnorm = 0.0f;
    return;
  }

  /* Compute Frobenius norm of Arnoldi residual matrix
   * For Arnoldi iteration: ||A*V - V*H|| where V is orthonormal basis */

  /* Use infinity norm (maximum row sum) for stability */
  char norm_type = 'I';
  float work_dummy;
  *arnorm = slange_(&norm_type, n, n, a, lda, &work_dummy);

  /* Alternative: compute Frobenius norm explicitly */
  float frobenius = 0.0f;
  for (int j = 0; j < *n; j++) {
    for (int i = 0; i < *n; i++) {
      float val = a[i + j * (*lda)];
      frobenius += val * val;
    }
  }
  frobenius = sqrtf(frobenius);

  /* Use smaller of infinity norm and Frobenius norm */
  if (frobenius < *arnorm) {
    *arnorm = frobenius;
  }

  /* Store result in arn array if provided */
  if (arn) {
    arn[0] = *arnorm;
  }
}

