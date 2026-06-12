/**
 * @file dptrfs.c
 * @brief Reference implementation of DPTRFS (packed triangular error bounds)
 */
#include <blas_reference.h>

extern void dtptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb,
          int *info);

/* Double precision packed triangular matrix refinement */
LAPACK_KERNEL FBR_EXPORT void dptrfs_(const char *uplo, const char *trans, const char *diag, const int *n,
                    const int *nrhs, const double *ap, const double *b, const int *ldb, double *x,
                    const int *ldx, double *ferr, double *berr, double *work, int *info) {
  int nn;
  int nrhs_val;
  int ldb_val;
  int ldx_val;
  int is_upper;
  int is_notrans;

  if (!info) {
    return;
  }

  nn = *n;
  nrhs_val = *nrhs;
  ldb_val = *ldb;
  ldx_val = *ldx;
  *info = 0;
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (nrhs_val < 0) {
    *info = -5;
    return;
  }
  if (ldb_val < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }
  if (ldx_val < (nn > 1 ? nn : 1)) {
    *info = -10;
    return;
  }

  if (nn == 0 || nrhs_val == 0) {
    for (int rhs = 0; rhs < nrhs_val; ++rhs) {
      ferr[rhs] = 0.0;
      berr[rhs] = 0.0;
    }
    return;
  }

  is_upper = (*uplo == 'U' || *uplo == 'u');
  is_notrans = (*trans == 'N' || *trans == 'n');

  for (int rhs = 0; rhs < nrhs_val; ++rhs) {
    for (int row = 0; row < nn; ++row) {
      work[row] = b[row + (rhs * ldb_val)];
    }

    if (is_upper) {
      if (is_notrans) {
        for (int col = 0; col < nn; ++col) {
          const double xval = x[col + (rhs * ldx_val)];

          for (int row = 0; row <= col; ++row) {
            work[row] -= ap[(col * (col + 1) / 2) + row] * xval;
          }
        }
      } else {
        for (int row = 0; row < nn; ++row) {
          double sum = 0.0;
          const int jc = row * (row + 1) / 2;

          for (int col = 0; col <= row; ++col) {
            sum += ap[jc + col] * x[col + (rhs * ldx_val)];
          }
          work[row] -= sum;
        }
      }
    } else {
      if (is_notrans) {
        for (int col = 0; col < nn; ++col) {
          const double xval = x[col + (rhs * ldx_val)];
          const int jc = col * (2 * nn - col + 1) / 2;

          for (int row = col; row < nn; ++row) {
            work[row] -= ap[jc + (row - col)] * xval;
          }
        }
      } else {
        for (int row = 0; row < nn; ++row) {
          double sum = 0.0;
          const int jc = row * (2 * nn - row + 1) / 2;

          for (int col = row; col < nn; ++col) {
            sum += ap[jc + (col - row)] * x[col + (rhs * ldx_val)];
          }
          work[row] -= sum;
        }
      }
    }

    {
      double max_berr = 0.0;

      for (int row = 0; row < nn; ++row) {
        double denom = fabs(b[row + (rhs * ldb_val)]);

        if (is_upper) {
          if (is_notrans) {
            for (int col = row; col < nn; ++col) {
              denom += fabs(ap[(col * (col + 1) / 2) + row]) * fabs(x[col + (rhs * ldx_val)]);
            }
          } else {
            for (int col = 0; col <= row; ++col) {
              denom += fabs(ap[(row * (row + 1) / 2) + col]) * fabs(x[col + (rhs * ldx_val)]);
            }
          }
        } else {
          if (is_notrans) {
            for (int col = 0; col <= row; ++col) {
              const int jc = col * (2 * nn - col + 1) / 2;

              denom += fabs(ap[jc + (row - col)]) * fabs(x[col + (rhs * ldx_val)]);
            }
          } else {
            for (int col = row; col < nn; ++col) {
              const int jc = row * (2 * nn - row + 1) / 2;

              denom += fabs(ap[jc + (col - row)]) * fabs(x[col + (rhs * ldx_val)]);
            }
          }
        }

        {
          const double ratio = (denom > 0.0) ? (fabs(work[row]) / denom) : fabs(work[row]);

          if (ratio > max_berr) {
            max_berr = ratio;
          }
        }
      }
      berr[rhs] = max_berr;
    }

    {
      char uplo_c = *uplo;
      char trans_c = *trans;
      char diag_c = *diag;
      int one = 1;
      int solve_info = 0;

      dtptrs_(&uplo_c, &trans_c, &diag_c, &nn, &one, (double *)ap, work, &nn, &solve_info);
      if (solve_info != 0) {
        *info = solve_info;
        return;
      }
    }

    {
      double dnorm = 0.0;
      double xnorm = 0.0;

      for (int row = 0; row < nn; ++row) {
        const double ad = fabs(work[row]);
        const double ax = fabs(x[row + (rhs * ldx_val)]);

        if (ad > dnorm) {
          dnorm = ad;
        }
        if (ax > xnorm) {
          xnorm = ax;
        }
      }
      ferr[rhs] = (xnorm > 0.0) ? (dnorm / xnorm) : dnorm;
    }
  }
}

