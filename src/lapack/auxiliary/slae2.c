/**
 * @file slae2.c
 * @brief SLAE2 - Compute eigenvalues of 2x2 symmetric matrix
 * Given matrix [[a,b],[b,c]], computes eigenvalues rt1 >= rt2
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slae2_(const float *a, const float *b, const float *c,
                          float *rt1, float *rt2) {
  // Eigenvalues of [[a,b],[b,c]]
  // Characteristic equation: lambda^2 - (a+c)*lambda + (ac-b^2) = 0
  float sm = *a + *c;
  float df = *a - *c;
  float adf = fabsf(df);
  float tb = *b + *b;
  float ab = fabsf(tb);
  float acmx = (*a > *c) ? *a : *c;
  float acmn = (*a < *c) ? *a : *c;

  if (adf > ab) {
    float rt = adf * sqrtf(1.0f + (ab / adf) * (ab / adf));
    *rt1 = (sm + rt) * 0.5f;
    *rt2 = (sm - rt) * 0.5f;
  } else if (adf < ab) {
    float rt = ab * sqrtf(1.0f + (adf / ab) * (adf / ab));
    *rt1 = (sm + rt) * 0.5f;
    *rt2 = (sm - rt) * 0.5f;
  } else {
    // adf == ab
    float rt = ab * sqrtf(2.0f);
    *rt1 = (sm + rt) * 0.5f;
    *rt2 = (sm - rt) * 0.5f;
  }
}


