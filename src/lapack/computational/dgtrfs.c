/* dgtrfs */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"
#include <stdlib.h>

extern void dgttrs_(const char *trans, const int *n, const int *nrhs, double *dl, double *d, double *du, double *du2,
                    const int *ipiv, double *B, const int *ldb, int *info);

static double dgtrfs_abs(double value) {
    return (value >= 0.0) ? value : -value;
}

LAPACK_KERNEL FBR_EXPORT void dgtrfs_(const char *trans, const int *n, const int *nrhs, const double *dl,
             const double *d, const double *du, const double *dlf,
             const double *df, const double *duf, const double *du2,
             const int *ipiv, const double *b, const int *ldb, double *x,
             const int *ldx, double *ferr, double *berr, double *work,
             int *iwork, int *info) {
    int correction_info;
    int one = 1;
    int transpose;
    int work_ldb;
    int n_val = *n;
    int nrhs_val = *nrhs;
    int ldb_val = *ldb;
    int ldx_val = *ldx;

    (void)iwork;
    *info = 0;

    if (trans[0] != 'N' && trans[0] != 'T' && trans[0] != 'C') {
        *info = -1;
        return;
    }
  if (n_val < 0) {
    *info = -2;
    return;
  }
  if (nrhs_val < 0) {
    *info = -3;
    return;
  }
  if (ldb_val < 1 || (n_val > 0 && ldb_val < n_val)) {
      *info = -13;
      return;
  }
  if (ldx_val < 1 || (n_val > 0 && ldx_val < n_val)) {
      *info = -15;
      return;
  }

  if (n_val == 0 || nrhs_val == 0) {
      for (int j = 0; j < nrhs_val; j++) {
          ferr[j] = 0.0;
          berr[j] = 0.0;
      }
      return;
  }

  transpose = (trans[0] == 'T' || trans[0] == 'C');
  work_ldb = n_val;

  for (int j = 0; j < nrhs_val; j++) {
      const double *b_rhs = b + ((long)j * ldb_val);
      double *x_rhs = x + ((long)j * ldx_val);
      double berr_val = 0.0;
      double correction_norm = 0.0;
      double solution_norm = 0.0;

      for (int i = 0; i < n_val; i++) {
          double ax = d[i] * x_rhs[i];
          double denom = dgtrfs_abs(b_rhs[i]) + dgtrfs_abs(d[i]) * dgtrfs_abs(x_rhs[i]);

          if (!transpose) {
              if (i > 0) {
                  ax += dl[i - 1] * x_rhs[i - 1];
                  denom += dgtrfs_abs(dl[i - 1]) * dgtrfs_abs(x_rhs[i - 1]);
              }
              if (i + 1 < n_val) {
                  ax += du[i] * x_rhs[i + 1];
                  denom += dgtrfs_abs(du[i]) * dgtrfs_abs(x_rhs[i + 1]);
              }
          } else {
              if (i > 0) {
                  ax += du[i - 1] * x_rhs[i - 1];
                  denom += dgtrfs_abs(du[i - 1]) * dgtrfs_abs(x_rhs[i - 1]);
              }
              if (i + 1 < n_val) {
                  ax += dl[i] * x_rhs[i + 1];
                  denom += dgtrfs_abs(dl[i]) * dgtrfs_abs(x_rhs[i + 1]);
              }
          }

          work[i] = b_rhs[i] - ax;
          if (denom > 0.0) {
              double ratio = dgtrfs_abs(work[i]) / denom;
              if (ratio > berr_val) {
                  berr_val = ratio;
              }
          } else if (dgtrfs_abs(work[i]) > 0.0) {
              berr_val = 1.0;
          }
      }

      correction_info = 0;
      dgttrs_(trans, n, &one, (double *)dlf, (double *)df, (double *)duf, (double *)du2, ipiv, work, &work_ldb,
              &correction_info);
      if (correction_info != 0) {
          *info = correction_info;
          return;
      }

      for (int i = 0; i < n_val; i++) {
          double correction_abs = dgtrfs_abs(work[i]);
          x_rhs[i] += work[i];
          if (correction_abs > correction_norm) {
              correction_norm = correction_abs;
          }
          if (dgtrfs_abs(x_rhs[i]) > solution_norm) {
              solution_norm = dgtrfs_abs(x_rhs[i]);
          }
      }

      ferr[j] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
      berr[j] = berr_val;
  }
}
