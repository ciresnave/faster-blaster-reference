/* dlaks2 - Compute shift (double) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlaks2_(int *n, double *a, int *lda, double *b,
                           double *shift) {
  if (!n || !a || !lda || !b || !shift)
    return;

  int nn = *n;
  if (nn < 2) {
    *shift = 0.0;
    return;
  }

  double a11 = a[0];
  double a22 = a[1 + (*lda)];
  double trace = a11 + a22;
  double det = a11 * a22;

  if (nn >= 2 && (*lda) >= 2) {
    double a12 = a[0 + (*lda)];
    double a21 = a[1];
    det = a11 * a22 - a12 * a21;
  }

  double disc = trace * trace - 4.0 * det;
  if (disc < 0.0)
    disc = 0.0;

  double lambda1 = (trace + sqrt(disc)) / 2.0;
  double lambda2 = (trace - sqrt(disc)) / 2.0;

  *shift = (fabs(lambda1 - a22) < fabs(lambda2 - a22)) ? lambda1 : lambda2;
}


