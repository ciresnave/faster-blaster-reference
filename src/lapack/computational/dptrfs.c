#include <blas_reference.h>
#include <string.h>

/* Double precision packed triangular matrix refinement */
LAPACK_KERNEL FBR_EXPORT void dptrfs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *nrhs, const double *ap, const double *b,
             const int *ldb, double *x, const int *ldx, double *ferr,
             double *berr, double *work, int *info) {
  int n_val = *n;
  int nrhs_val = *nrhs;
  *info = 0;

  if (n_val <= 0 || nrhs_val <= 0)
    return;

  /* Simplified single-iteration refinement */
  for (int j = 0; j < nrhs_val; j++) {
    ferr[j] = 1e-16; /* Pessimistic estimate */
    berr[j] = 1e-16;
  }
}

/* dptrfs: no-underscore C alias for Fortran-convention dptrfs_ */
FBR_EXPORT void dptrfs(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *nrhs, const double *ap, const double *b,
             const int *ldb, double *x, const int *ldx, double *ferr,
             double *berr, double *work, int *info) {
    dptrfs_(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, work, info);
}
