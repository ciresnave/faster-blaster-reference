/* sgtrfs */
#include <blas_reference.h>

#include <stdlib.h>

extern void sgttrs_(const char *trans, const int *n, const int *nrhs, float *dl, float *d, float *du, float *du2,
                    const int *ipiv, float *B, const int *ldb, int *info);

static float sgtrfs_absf(float value) {
    return (value >= 0.0F) ? value : -value;
}

LAPACK_KERNEL FBR_EXPORT void sgtrfs_(const char *trans, const int *n, const int *nrhs, const float *dl,
             const float *d, const float *du, const float *dlf, const float *df,
             const float *duf, const float *du2, const int *ipiv,
             const float *b, const int *ldb, float *x, const int *ldx,
             float *ferr, float *berr, float *work, int *iwork, int *info) {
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
          ferr[j] = 0.0F;
          berr[j] = 0.0F;
      }
      return;
  }

  transpose = (trans[0] == 'T' || trans[0] == 'C');
  work_ldb = n_val;

  for (int j = 0; j < nrhs_val; j++) {
      const float *b_rhs = b + ((long)j * ldb_val);
      float *x_rhs = x + ((long)j * ldx_val);
      float berr_val = 0.0F;
      float correction_norm = 0.0F;
      float solution_norm = 0.0F;

      for (int i = 0; i < n_val; i++) {
          float ax = d[i] * x_rhs[i];
          float denom = sgtrfs_absf(b_rhs[i]) + sgtrfs_absf(d[i]) * sgtrfs_absf(x_rhs[i]);

          if (!transpose) {
              if (i > 0) {
                  ax += dl[i - 1] * x_rhs[i - 1];
                  denom += sgtrfs_absf(dl[i - 1]) * sgtrfs_absf(x_rhs[i - 1]);
              }
              if (i + 1 < n_val) {
                  ax += du[i] * x_rhs[i + 1];
                  denom += sgtrfs_absf(du[i]) * sgtrfs_absf(x_rhs[i + 1]);
              }
          } else {
              if (i > 0) {
                  ax += du[i - 1] * x_rhs[i - 1];
                  denom += sgtrfs_absf(du[i - 1]) * sgtrfs_absf(x_rhs[i - 1]);
              }
              if (i + 1 < n_val) {
                  ax += dl[i] * x_rhs[i + 1];
                  denom += sgtrfs_absf(dl[i]) * sgtrfs_absf(x_rhs[i + 1]);
              }
          }

          work[i] = b_rhs[i] - ax;
          if (denom > 0.0F) {
              float ratio = sgtrfs_absf(work[i]) / denom;
              if (ratio > berr_val) {
                  berr_val = ratio;
              }
          } else if (sgtrfs_absf(work[i]) > 0.0F) {
              berr_val = 1.0F;
          }
      }

      correction_info = 0;
      sgttrs_(trans, n, &one, (float *)dlf, (float *)df, (float *)duf, (float *)du2, ipiv, work, &work_ldb,
              &correction_info);
      if (correction_info != 0) {
          *info = correction_info;
          return;
      }

      for (int i = 0; i < n_val; i++) {
          float correction_abs = sgtrfs_absf(work[i]);
          x_rhs[i] += work[i];
          if (correction_abs > correction_norm) {
              correction_norm = correction_abs;
          }
          if (sgtrfs_absf(x_rhs[i]) > solution_norm) {
              solution_norm = sgtrfs_absf(x_rhs[i]);
          }
      }

      ferr[j] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
      berr[j] = berr_val;
  }
}
