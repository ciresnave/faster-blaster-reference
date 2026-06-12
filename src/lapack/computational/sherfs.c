/* sherfs */
#include <blas_reference.h>

extern void ssytrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
          float *b, const int *ldb, int *info);

static float sherfs_abs(float value) {
  return fabsf(value);
}

static float sherfs_get_entry(char uplo, const float *a, int lda, int row, int col) {
  if (uplo == 'L' || uplo == 'l') {
    return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
  }

  return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

LAPACK_KERNEL FBR_EXPORT void sherfs_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *af,
             int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx,
             float *ferr, float *berr, float *work, int *lwork, int *iwork,
             int *info) {
  const int n_val = *n;
  const int nrhs_val = *nrhs;
  const int lda_val = *lda;
  const int ldaf_val = *ldaf;
  const int ldb_val = *ldb;
  const int ldx_val = *ldx;
  const int one = 1;
  const char uplo_val = *uplo;

  (void)lwork;
  (void)iwork;

  *info = 0;
  if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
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
  if (lda_val < 1 || (n_val > 0 && lda_val < n_val)) {
    *info = -5;
    return;
  }
  if (ldaf_val < 1 || (n_val > 0 && ldaf_val < n_val)) {
    *info = -7;
    return;
  }
  if (ldb_val < 1 || (n_val > 0 && ldb_val < n_val)) {
    *info = -10;
    return;
  }
  if (ldx_val < 1 || (n_val > 0 && ldx_val < n_val)) {
    *info = -12;
    return;
  }

  if (n_val == 0 || nrhs_val == 0) {
    for (int rhs = 0; rhs < nrhs_val; ++rhs) {
      ferr[rhs] = 0.0F;
      berr[rhs] = 0.0F;
    }
    return;
  }

  for (int rhs = 0; rhs < nrhs_val; ++rhs) {
    float *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
    float *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
    float berr_val = 0.0F;
    float correction_norm = 0.0F;
    float solution_norm = 0.0F;
    int correction_info = 0;

    for (int row = 0; row < n_val; ++row) {
      float ax = 0.0F;
      float denom = sherfs_abs(b_rhs[row]);

      for (int col = 0; col < n_val; ++col) {
        const float entry = sherfs_get_entry(uplo_val, a, lda_val, row, col);

        ax += entry * x_rhs[col];
        denom += sherfs_abs(entry) * sherfs_abs(x_rhs[col]);
      }

      work[row] = b_rhs[row] - ax;
      if (denom > 0.0F) {
        const float ratio = sherfs_abs(work[row]) / denom;

        if (ratio > berr_val) {
          berr_val = ratio;
        }
      } else if (sherfs_abs(work[row]) > 0.0F) {
        berr_val = 1.0F;
      }
    }

    ssytrs_(&uplo_val, n, &one, af, ldaf, ipiv, work, n, &correction_info);
    if (correction_info != 0) {
      *info = correction_info;
      return;
    }

    for (int row = 0; row < n_val; ++row) {
      const float correction_abs = sherfs_abs(work[row]);

      x_rhs[row] += work[row];
      if (correction_abs > correction_norm) {
        correction_norm = correction_abs;
      }
      if (sherfs_abs(x_rhs[row]) > solution_norm) {
        solution_norm = sherfs_abs(x_rhs[row]);
      }
    }

    ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
    berr[rhs] = berr_val;
  }
}
