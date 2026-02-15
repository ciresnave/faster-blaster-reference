/* drcond - Estimate reciprocal condition number for double precision matrix */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void drcond_(int *n, double *a, int *lda, double *anorm,
                           double *rcond, int *info) {
  if (*n <= 0) {
    *info = -1;
    return;
  }
  if (!a || !anorm || !rcond) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n, ldaa = *lda;
  double anormm = *anorm;

  if (anormm <= 0.0) {
    *rcond = 0.0;
    return;
  }

  // Estimate ||inv(A)|| using diagonal elements
  double ainvnorm = 0.0;
  for (int i = 0; i < nn; i++) {
    double aii = fabs(a[i + i * ldaa]);
    if (aii > 0.0) {
      ainvnorm += 1.0 / aii;
    } else {
      *rcond = 0.0;
      return;
    }
  }

  // rcond = 1 / (||A|| * ||inv(A)||)
  *rcond = 1.0 / (anormm * ainvnorm);
}


