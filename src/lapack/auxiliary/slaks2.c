/* slaks2 - Compute shift for 2x2 eigenvalue problem */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slaks2_(int *n, float *a, int *lda, float *b, float *shift) {
  if (!n || !a || !lda || !b || !shift)
    return;

  int nn = *n;
  if (nn < 2) {
    *shift = 0.0f;
    return;
  }

  // For 2x2 matrix [a11 a12; a21 a22], compute Wilkinson shift
  // shift = eigenvalue of bottom-right 2x2 closer to a22
  float a11 = a[0];
  float a22 = a[1 + (*lda)];
  float trace = a11 + a22;
  float det = a11 * a22;

  if (nn >= 2 && (*lda) >= 2) {
    float a12 = a[0 + (*lda)];
    float a21 = a[1];
    det = a11 * a22 - a12 * a21;
  }

  // Eigenvalues: (trace ± sqrt(trace^2 - 4*det))/2
  float disc = trace * trace - 4.0f * det;
  if (disc < 0.0f)
    disc = 0.0f;

  float lambda1 = (trace + sqrtf(disc)) / 2.0f;
  float lambda2 = (trace - sqrtf(disc)) / 2.0f;

  // Choose eigenvalue closer to a22
  *shift = (fabsf(lambda1 - a22) < fabsf(lambda2 - a22)) ? lambda1 : lambda2;
}


