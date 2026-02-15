/**
 * @file dlae2.c
 * @brief DLAE2 - Compute eigenvalues of 2x2 symmetric matrix (double)
 * Given matrix [[a,b],[b,c]], computes eigenvalues rt1 >= rt2
 */

#include <math.h>
#include <blas_reference.h>

/* dlae2 - Compute eigenvalues 2x2 symmetric matrix */
LAPACK_AUX void dlae2_(double *a, double *b, double *c, double *rt1,
                          double *rt2) {
  if (!a || !b || !c || !rt1 || !rt2)
    return;

  double sm = *a + *c;
  double df = *a - *c;
  double adf = fabs(df);
  double tb = *b + *b;
  double ab = fabs(tb);

  if (adf > ab) {
    double rt = adf * sqrt(1.0 + (ab / adf) * (ab / adf));
    *rt1 = (sm + rt) * 0.5;
    *rt2 = (sm - rt) * 0.5;
  } else if (adf < ab) {
    double rt = ab * sqrt(1.0 + (adf / ab) * (adf / ab));
    *rt1 = (sm + rt) * 0.5;
    *rt2 = (sm - rt) * 0.5;
  } else {
    double rt = ab * sqrt(2.0);
    *rt1 = (sm + rt) * 0.5;
    *rt2 = (sm - rt) * 0.5;
  }
}


