/* dlarlj - Apply sequence of Jacobi rotations to a matrix */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarlj_(int *n, double *a, int *lda, int *firstc, int *lastc,
                           double *tau, double *c, double *s) {
  if (*n <= 0)
    return;
  if (!a || !c || !s)
    return;

  int nn = *n, ldaa = *lda;
  int first = *firstc - 1; // Convert to 0-based
  int last = *lastc - 1;

  if (first < 0 || last >= nn || first > last)
    return;

  // Apply rotations to columns first:last
  for (int col = first; col <= last; col++) {
    double cc = c[col];
    double ss = s[col];

    // Apply rotation to column col and col+1
    if (col + 1 <= last) {
      for (int row = 0; row < nn; row++) {
        double temp1 = a[row + col * ldaa];
        double temp2 = a[row + (col + 1) * ldaa];
        a[row + col * ldaa] = cc * temp1 - ss * temp2;
        a[row + (col + 1) * ldaa] = ss * temp1 + cc * temp2;
      }
    }
  }
}


