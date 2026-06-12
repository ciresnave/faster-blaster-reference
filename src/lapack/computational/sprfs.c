/**
 * @file sprfs.c
 * @brief Reference implementation of SPRFS (real float symmetric packed iterative refinement)
 */
#include <blas_reference.h>

extern void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

static inline int sprfs_pu(int row, int col) {
  return ((col * (col + 1)) / 2) + row;
}

static inline int sprfs_pl(int row, int col, int n) {
  return ((col * (((2 * n) - col) + 1)) / 2) + (row - col);
}

static float sprfs_entry(const float *ap, int n, int upper, int row, int col) {
  if (upper) {
    if (row > col) {
      const int temp = row;

      row = col;
      col = temp;
    }
    return ap[sprfs_pu(row, col)];
  }

  if (row < col) {
    const int temp = row;

    row = col;
    col = temp;
  }
  return ap[sprfs_pl(row, col, n)];
}

/* Symmetric packed refinement */
LAPACK_KERNEL FBR_EXPORT void sprfs_(const char *uplo, const int *n, const int *nrhs, const float *ap,
                   const float *afp, const int *ipiv, const float *b, const int *ldb, float *x,
                   const int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info) {
  int nn;
  int nrhss;
  int ldb_val;
  int ldx_val;
  int one;
  int ldb_work;
  int upper;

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
  ldb_val = (ldb != NULL) ? *ldb : 0;
  ldx_val = (ldx != NULL) ? *ldx : 0;
  if (!ldb || ldb_val < ((nn > 0) ? nn : 1)) {
    *info = -8;
    return;
  }
  if (!ldx || ldx_val < ((nn > 0) ? nn : 1)) {
    *info = -10;
    return;
  }

  one = 1;
  ldb_work = nn;
  upper = (*uplo == 'U' || *uplo == 'u');

  for (int rhs = 0; rhs < nrhss; ++rhs) {
    ferr[rhs] = 0.0F;
    berr[rhs] = 0.0F;
  }
  if (nn == 0 || nrhss == 0) {
    return;
  }

  (void)iwork;
  for (int rhs = 0; rhs < nrhss; ++rhs) {
    const float *b_rhs = b + ((ptrdiff_t)rhs * ldb_val);
    float *x_rhs = x + ((ptrdiff_t)rhs * ldx_val);
    float berr_val = 0.0F;
    float correction_norm = 0.0F;
    float solution_norm = 0.0F;
    int correction_info = 0;

    for (int row = 0; row < nn; ++row) {
      float ax = 0.0F;
      float denom = fabsf(b_rhs[row]);

      for (int col = 0; col < nn; ++col) {
        const float entry = sprfs_entry(ap, nn, upper, row, col);

        ax += entry * x_rhs[col];
        denom += fabsf(entry) * fabsf(x_rhs[col]);
      }

      work[row] = b_rhs[row] - ax;
      if (denom > 0.0F) {
        const float ratio = fabsf(work[row]) / denom;

        if (ratio > berr_val) {
          berr_val = ratio;
        }
      } else if (fabsf(work[row]) > 0.0F) {
        berr_val = 1.0F;
      }
    }

    ssptrs_((char *)uplo, (int *)n, &one, (float *)afp, (int *)ipiv, work, &ldb_work, &correction_info);
    if (correction_info != 0) {
      *info = correction_info;
      return;
    }

    for (int row = 0; row < nn; ++row) {
      const float correction_abs = fabsf(work[row]);

      x_rhs[row] += work[row];
      if (correction_abs > correction_norm) {
        correction_norm = correction_abs;
      }
      if (fabsf(x_rhs[row]) > solution_norm) {
        solution_norm = fabsf(x_rhs[row]);
      }
    }

    ferr[rhs] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
    berr[rhs] = berr_val;
  }
}
