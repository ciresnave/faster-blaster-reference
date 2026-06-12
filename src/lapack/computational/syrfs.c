/**
 * @file syrfs.c
 * @brief Reference implementation of SYRFS (real float symmetric iterative refinement)
 */
#include <blas_reference.h>

extern void ssytrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, const int *ipiv,
          float *b, const int *ldb, int *info);

static float syrfs_abs(float value) {
  return fabsf(value);
}

static float syrfs_get_entry(char uplo, const float *a, int lda, int row, int col) {
  if (uplo == 'L' || uplo == 'l') {
    return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
  }

  return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

/* Symmetric refinement */
LAPACK_KERNEL FBR_EXPORT void syrfs_(const char *uplo, const int *n, const int *nrhs, const float *a,
                   const int *lda, const float *af, const int *ldaf, const int *ipiv,
                   const float *b, const int *ldb, float *x, const int *ldx, float *ferr,
                   float *berr, float *work, int *iwork, int *info) {
  int nn;
  int nrhss;
  int lda_val;
  int ldaf_val;
  int ldb_val;
  int ldx_val;
  int one;
  char uplo_val;

  if (!info) {
    return;
  }

  *info = 0;
  if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
    *info = -1;
    return;
  }
  if (!n || *n < 0) {
    *info = -2;
    return;
  }
  if (!nrhs || *nrhs < 0) {
    *info = -3;
    return;
  }

  nn = *n;
  nrhss = *nrhs;
  lda_val = (lda != NULL) ? *lda : 0;
  ldaf_val = (ldaf != NULL) ? *ldaf : 0;
  ldb_val = (ldb != NULL) ? *ldb : 0;
  ldx_val = (ldx != NULL) ? *ldx : 0;
  one = 1;
  uplo_val = *uplo;

  (void)iwork;

  if (!lda || lda_val < ((nn > 0) ? nn : 1)) {
    *info = -5;
    return;
  }
  if (!ldaf || ldaf_val < ((nn > 0) ? nn : 1)) {
    *info = -7;
    return;
  }
  if (!ldb || ldb_val < ((nn > 0) ? nn : 1)) {
    *info = -10;
    return;
  }
  if (!ldx || ldx_val < ((nn > 0) ? nn : 1)) {
    *info = -12;
    return;
  }

  if (nn == 0 || nrhss == 0) {
    for (int rhs = 0; rhs < nrhss; ++rhs) {
      ferr[rhs] = 0.0F;
      berr[rhs] = 0.0F;
    }
    return;
  }

  for (int rhs = 0; rhs < nrhss; ++rhs) {
    const ptrdiff_t b_offset = ((ptrdiff_t)rhs * (ptrdiff_t)ldb_val);
    const ptrdiff_t x_offset = ((ptrdiff_t)rhs * (ptrdiff_t)ldx_val);
    const float *b_rhs = b + b_offset;
    float *x_rhs = x + x_offset;
    float berr_val = 0.0F;
    float correction_norm = 0.0F;
    float solution_norm = 0.0F;
    int correction_info = 0;

    for (int row = 0; row < nn; ++row) {
      float ax = 0.0F;
      float denom = syrfs_abs(b_rhs[row]);

      for (int col = 0; col < nn; ++col) {
        const float entry = syrfs_get_entry(uplo_val, a, lda_val, row, col);

        ax += entry * x_rhs[col];
        denom += syrfs_abs(entry) * syrfs_abs(x_rhs[col]);
      }

      work[row] = b_rhs[row] - ax;
      if (denom > 0.0F) {
        const float ratio = syrfs_abs(work[row]) / denom;

        if (ratio > berr_val) {
          berr_val = ratio;
        }
      } else if (syrfs_abs(work[row]) > 0.0F) {
        berr_val = 1.0F;
      }
    }

    ssytrs_(&uplo_val, (int *)n, &one, af, (int *)ldaf, (int *)ipiv, work, (int *)n, &correction_info);
    if (correction_info != 0) {
      *info = correction_info;
      return;
    }

    for (int row = 0; row < nn; ++row) {
      const float correction_abs = syrfs_abs(work[row]);

      x_rhs[row] += work[row];
      if (correction_abs > correction_norm) {
        correction_norm = correction_abs;
      }
      if (syrfs_abs(x_rhs[row]) > solution_norm) {
        solution_norm = syrfs_abs(x_rhs[row]);
      }
    }

    ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
    berr[rhs] = berr_val;
  }
}
