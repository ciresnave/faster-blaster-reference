/* Equilibrate Cholesky */
#include <blas_reference.h>
#include <string.h>

/* Positive definite matrix equilibration */
LAPACK_KERNEL FBR_EXPORT void dpoequ_(const int *n, const double *A, const int *lda, double *s,
             double *scond, double *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

  int n_val = *n;
  int lda_val = *lda;
  *info = 0;
  *amax = 0.0;

  if (n_val < 0) {
    *info = -1;
    return;
  }
  if (lda_val < (n_val > 1 ? n_val : 1)) {
    *info = -3;
    return;
  }
  if (n_val == 0) {
    *scond = 1.0;
    return;
  }

  double smin = DBL_MAX;
  double smax = 0.0;

  for (int i = 0; i < n_val; i++) {
    double aii = A[i + i * lda_val];
    *amax = fmax(*amax, aii);
    if (aii <= 0.0) {
      *info = i + 1;
      return;
    }
    smin = fmin(smin, aii);
    smax = fmax(smax, aii);
    s[i] = 1.0 / sqrt(aii);
  }

  *scond = sqrt(smin / smax);
}


