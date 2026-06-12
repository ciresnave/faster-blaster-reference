/* strfs - Provide error bounds for real single triangular systems. */
#include <blas_reference.h>

extern void strtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a,
                    int *lda, float *b, int *ldb, int *info);

static float strfs_abs(float value) {
  return fabsf(value);
}

static float strfs_get_op_a(char uplo, char trans, char diag, const float *a, int lda, int row, int col) {
  int unit_diag = (diag == 'U' || diag == 'u');

  if (trans == 'N' || trans == 'n') {
    if ((uplo == 'U' || uplo == 'u') && row > col) {
      return 0.0F;
    }
    if ((uplo == 'L' || uplo == 'l') && row < col) {
      return 0.0F;
    }
    if (row == col && unit_diag) {
      return 1.0F;
    }
    return a[row + (col * lda)];
  }

  if ((uplo == 'U' || uplo == 'u') && col > row) {
    return 0.0F;
  }
  if ((uplo == 'L' || uplo == 'l') && col < row) {
    return 0.0F;
  }
  if (row == col && unit_diag) {
    return 1.0F;
  }
  return a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void strfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                   float *a, int *lda, float *b, int *ldb, float *x, int *ldx, float *ferr,
                   float *berr, float *work, int *iwork, int *info) {
  if (!uplo || !trans || !diag || !n || !nrhs || !lda || !ldb || !ldx || !ferr || !berr || !info) {
    return;
  }

  int n_val = *n;
  int nrhs_val = *nrhs;
  int lda_val = *lda;
  int ldb_val = *ldb;
  int ldx_val = *ldx;

  (void)iwork;

  *info = 0;
  if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
    *info = -1;
    return;
  }
  if (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't' && *trans != 'C' && *trans != 'c') {
    *info = -2;
    return;
  }
  if (*diag != 'N' && *diag != 'n' && *diag != 'U' && *diag != 'u') {
    *info = -3;
    return;
  }
  if (n_val < 0) {
    *info = -4;
    return;
  }
  if (nrhs_val < 0) {
    *info = -5;
    return;
  }
  if (lda_val < (n_val > 0 ? n_val : 1)) {
    *info = -7;
    return;
  }
  if (ldb_val < (n_val > 0 ? n_val : 1)) {
    *info = -9;
    return;
  }
  if (ldx_val < (n_val > 0 ? n_val : 1)) {
    *info = -11;
    return;
  }

  if (n_val == 0 || nrhs_val == 0) {
    for (int j = 0; j < nrhs_val; ++j) {
      ferr[j] = 0.0F;
      berr[j] = 0.0F;
    }
    return;
  }

  for (int j = 0; j < nrhs_val; ++j) {
    for (int i = 0; i < n_val; ++i) {
      work[i] = b[i + (j * ldb_val)];
    }

    float max_berr = 0.0F;
    for (int row = 0; row < n_val; ++row) {
      float denom = strfs_abs(b[row + (j * ldb_val)]);

      for (int col = 0; col < n_val; ++col) {
        float op_a = strfs_get_op_a(*uplo, *trans, *diag, a, lda_val, row, col);

        work[row] -= op_a * x[col + (j * ldx_val)];
        denom += strfs_abs(op_a) * strfs_abs(x[col + (j * ldx_val)]);
      }

      {
        float ratio = (denom > 0.0F) ? (strfs_abs(work[row]) / denom) : strfs_abs(work[row]);

        if (ratio > max_berr) {
          max_berr = ratio;
        }
      }
    }
    berr[j] = max_berr;

    {
      int one = 1;
      int solve_info = 0;
      int work_ld = n_val;

      strtrs_(uplo, trans, diag, &n_val, &one, a, &lda_val, work, &work_ld, &solve_info);
      if (solve_info != 0) {
        *info = solve_info;
        return;
      }
    }

    {
      float dnorm = 0.0F;
      float xnorm = 0.0F;

      for (int i = 0; i < n_val; ++i) {
        float delta = strfs_abs(work[i]);
        float xval = strfs_abs(x[i + (j * ldx_val)]);

        if (delta > dnorm) {
          dnorm = delta;
        }
        if (xval > xnorm) {
          xnorm = xval;
        }
      }

      ferr[j] = (xnorm > 0.0F) ? (dnorm / xnorm) : dnorm;
    }
  }
}
