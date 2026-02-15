/* dlasyf - Bunch-Kaufman factorization of real symmetric matrix */
#include <ctype.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void dlasyf_(char *uplo, int *n, int *nb, int *kb, double *a,
                           int *lda, int *ipiv, double *w, int *ldw,
                           int *info) {
  if (*n < 0 || *nb < 0) {
    *info = -2;
    return;
  }
  if (!a || !ipiv || !w) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n, nbb = *nb, ldaa = *lda, ldww = *ldw;
  char up = toupper(*uplo);
  *kb = 0;

  // Factorize the first nb columns using Bunch-Kaufman
  for (int k = 0; k < nbb && k < nn; k++) {
    // Find pivot
    int imax = k;
    double amax = fabs(a[k + k * ldaa]);
    for (int i = k + 1; i < nn; i++) {
      double val = fabs(a[i + k * ldaa]);
      if (val > amax) {
        amax = val;
        imax = i;
      }
    }

    if (amax < 1e-14) {
      // Singular block
      ipiv[k] = k + 1;
      *kb = k;
      continue;
    }

    // Check if 1x1 or 2x2 pivot
    double alpha = 0.6404; // (1 + sqrt(17))/8
    if (fabs(a[k + k * ldaa]) >= alpha * amax) {
      // Use 1x1 pivot
      ipiv[k] = k + 1;
      if (k > 0) {
        // Update remaining matrix
        double d = 1.0 / a[k + k * ldaa];
        for (int j = k + 1; j < nn; j++) {
          for (int i = k + 1; i < nn; i++) {
            a[i + j * ldaa] -= d * a[i + k * ldaa] * a[j + k * ldaa];
          }
        }
      }
    } else {
      // Use 2x2 pivot
      if (k + 1 < nn) {
        ipiv[k] = -(k + 2);
        ipiv[k + 1] = -(k + 2);
        *kb = k + 1;
        k++; // Skip next iteration
      } else {
        ipiv[k] = k + 1;
      }
    }
    *kb = k + 1;
  }
}


