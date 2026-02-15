/* cgebal - Balance complex general matrix for eigenvalue computation */
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void cgebal_(char *job, int *n, float *a, int *lda, int *ilo,
                           int *ihi, float *scale, int *info) {
  int nn = *n, lda_val = *lda;
  char job_type = toupper(*job);
  *info = 0;

  if (nn == 0) {
    *ilo = 1;
    *ihi = 0;
    return;
  }

  // Initialize scale factors
  for (int i = 0; i < nn; i++)
    scale[i] = 1.0f;

  if (job_type == 'N') {
    *ilo = 1;
    *ihi = nn;
    return;
  }

  // Permute to isolate eigenvalues if job = 'P' or 'B'
  int k = 0, l = nn - 1;

  if (job_type == 'S') {
    *ilo = 1;
    *ihi = nn;
  } else {
    // Find rows/columns with all zeros except diagonal
    int again = 1;
    while (again && l >= 0) {
      again = 0;
      for (int j = l; j >= 0; j--) {
        int row_zero = 1;
        for (int i = 0; i <= l; i++) {
          if (i != j) {
            int idx = 2 * (j + i * lda_val);
            if (a[idx] != 0.0f || a[idx + 1] != 0.0f) {
              row_zero = 0;
              break;
            }
          }
        }
        if (row_zero) {
          scale[l] = (float)(j + 1);
          if (j != l) {
            // Swap rows and columns
            for (int i = 0; i <= l; i++) {
              int idx1 = 2 * (j + i * lda_val);
              int idx2 = 2 * (l + i * lda_val);
              float tmp_re = a[idx1], tmp_im = a[idx1 + 1];
              a[idx1] = a[idx2];
              a[idx1 + 1] = a[idx2 + 1];
              a[idx2] = tmp_re;
              a[idx2 + 1] = tmp_im;
            }
            for (int i = 0; i < nn; i++) {
              int idx1 = 2 * (i + j * lda_val);
              int idx2 = 2 * (i + l * lda_val);
              float tmp_re = a[idx1], tmp_im = a[idx1 + 1];
              a[idx1] = a[idx2];
              a[idx1 + 1] = a[idx2 + 1];
              a[idx2] = tmp_re;
              a[idx2 + 1] = tmp_im;
            }
          }
          l--;
          again = 1;
          break;
        }
      }
    }

    // Search for columns with all zeros except diagonal
    again = 1;
    while (again && k <= l) {
      again = 0;
      for (int j = k; j <= l; j++) {
        int col_zero = 1;
        for (int i = k; i <= l; i++) {
          if (i != j) {
            int idx = 2 * (i + j * lda_val);
            if (a[idx] != 0.0f || a[idx + 1] != 0.0f) {
              col_zero = 0;
              break;
            }
          }
        }
        if (col_zero) {
          scale[k] = (float)(j + 1);
          if (j != k) {
            for (int i = 0; i <= l; i++) {
              int idx1 = 2 * (j + i * lda_val);
              int idx2 = 2 * (k + i * lda_val);
              float tmp_re = a[idx1], tmp_im = a[idx1 + 1];
              a[idx1] = a[idx2];
              a[idx1 + 1] = a[idx2 + 1];
              a[idx2] = tmp_re;
              a[idx2 + 1] = tmp_im;
            }
            for (int i = 0; i < nn; i++) {
              int idx1 = 2 * (i + j * lda_val);
              int idx2 = 2 * (i + k * lda_val);
              float tmp_re = a[idx1], tmp_im = a[idx1 + 1];
              a[idx1] = a[idx2];
              a[idx1 + 1] = a[idx2 + 1];
              a[idx2] = tmp_re;
              a[idx2 + 1] = tmp_im;
            }
          }
          k++;
          again = 1;
          break;
        }
      }
    }

    *ilo = k + 1;
    *ihi = l + 1;
  }

  if (job_type == 'P')
    return;

  // Balance the submatrix in rows k to l
  float radix = 2.0f;
  int converged = 0;
  while (!converged) {
    converged = 1;
    for (int i = k; i <= l; i++) {
      float c = 0.0f, r = 0.0f;
      for (int j = k; j <= l; j++) {
        if (j != i) {
          int idx_col = 2 * (i + j * lda_val);
          int idx_row = 2 * (j + i * lda_val);
          c += sqrtf(a[idx_col] * a[idx_col] + a[idx_col + 1] * a[idx_col + 1]);
          r += sqrtf(a[idx_row] * a[idx_row] + a[idx_row + 1] * a[idx_row + 1]);
        }
      }

      if (c != 0.0f && r != 0.0f) {
        float g = r / radix;
        float f = 1.0f;
        float s = c + r;

        while (c < g) {
          f *= radix;
          c *= radix * radix;
        }
        g = r * radix;
        while (c >= g) {
          f /= radix;
          c /= radix * radix;
        }

        if ((c + r) / f < 0.95f * s) {
          converged = 0;
          scale[i] *= f;
          // Scale row i
          for (int j = k; j < nn; j++) {
            int idx = 2 * (i + j * lda_val);
            a[idx] *= f;
            a[idx + 1] *= f;
          }
          // Scale column i
          for (int j = 0; j <= l; j++) {
            int idx = 2 * (j + i * lda_val);
            a[idx] /= f;
            a[idx + 1] /= f;
          }
        }
      }
    }
  }
}


