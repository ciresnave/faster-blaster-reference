/* dlarrw - Compute error bounds for eigenvalue window */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarrw_(int *n, double *d, double *l, double *ld2, int *m,
                           double *w, double *werr, int *info) {
  int nn = *n;
  *info = 0;
  if (nn <= 0) {
    *m = 0;
    return;
  }

  // Compute eigenvalue error bounds based on tridiagonal structure
  int count = 0;
  for (int i = 0; i < nn; i++) {
    if (w && werr) {
      // Estimate eigenvalue from diagonal
      double eig = d[i];

      // Error bound includes off-diagonal contributions
      double err = 0.0;
      if (i > 0 && l)
        err += fabs(l[i - 1]);
      if (i < nn - 1 && l)
        err += fabs(l[i]);

      w[count] = eig;
      werr[count] = err * 1e-10; // Machine precision scaling
      count++;
    }
  }

  *m = count;
}


