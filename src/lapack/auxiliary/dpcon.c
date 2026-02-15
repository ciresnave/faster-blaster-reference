/* dpcon - Estimate condition number of symmetric matrix after Bunch-Kaufman
 * factorization */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dpcon_(char *uplo, int *n, double *ap, int *ipiv,
                          double *anorm, double *rcond, double *work,
                          int *iwork, int *info) {
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (!ap || !ipiv || !anorm || !rcond) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n;
  double anormm = *anorm;

  if (nn == 0) {
    *rcond = 1.0;
    return;
  }

  if (anormm <= 0.0) {
    *rcond = 0.0;
    return;
  }

  // Estimate ||inv(A)|| using diagonal blocks from Bunch-Kaufman factorization
  // Packed storage: A(i,j) at ap[i + j*(j+1)/2] for upper, ap[i +
  // (2*n-j-1)*j/2] for lower
  double ainvnorm = 0.0;

  for (int k = 0; k < nn; k++) {
    if (ipiv[k] > 0) {
      // 1x1 pivot block
      int idx = (toupper(*uplo) == 'U') ? (k + k * (k + 1) / 2)
                                        : (k + (2 * nn - k - 1) * k / 2);
      double akk = fabs(ap[idx]);
      if (akk > 0.0) {
        ainvnorm += 1.0 / akk;
      } else {
        *rcond = 0.0;
        return;
      }
    } else if (k < nn - 1 && ipiv[k] < 0 && ipiv[k + 1] == ipiv[k]) {
      // 2x2 pivot block
      ainvnorm += 2.0; // Rough estimate for 2x2 block
      k++;             // Skip next entry
    }
  }

  *rcond = 1.0 / (anormm * ainvnorm);
}


