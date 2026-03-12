/* SSYTRF_ROOK - Bunch-Kaufman factorization symmetric with rook pivoting
 * (single) */
#include <blas_reference.h>
#include <string.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))

static void sswap_row_col(int n, float *a, int lda, int i, int j) {
  if (i == j)
    return;
  for (int k = 0; k < n; k++) {
    float temp = a[i + k * lda];
    a[i + k * lda] = a[j + k * lda];
    a[j + k * lda] = temp;
  }
}

LAPACK_KERNEL FBR_EXPORT void ssytrf_rook_(const char *uplo, const int *n, float *a, const int *lda,
                  int *ipiv, float *work, const int *lwork, int *info) {
  /* SSYTRF_ROOK: Bunch-Kaufman factorization using rook pivoting
   * Computes A = U*D*U^T or A = L*D*L^T with rook pivoting
   * where U (or L) is unit triangular, D is block diagonal with 1x1 and 2x2
   * blocks.
   *
   * Rook pivoting provides better numerical stability than standard pivoting.
   */

  int nn = *n;
  int ldaa = *lda;
  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  int lquery = (*lwork == -1);

  *info = 0;

  // Validate input
  if (!upper && !(uplo[0] == 'L' || uplo[0] == 'l')) {
    *info = -1;
  } else if (nn < 0) {
    *info = -2;
  } else if (ldaa < MAX(1, nn)) {
    *info = -4;
  } else if (*lwork < 1 && !lquery) {
    *info = -7;
  }

  if (*info != 0)
    return;

  // Workspace query
  if (lquery) {
    work[0] = (float)nn;
    return;
  }

  // Quick return if possible
  if (nn == 0)
    return;

  // Constants for rook pivoting
  const float alpha = (1.0f + sqrtf(17.0f)) / 8.0f; // ~0.6404

  if (upper) {
    // Factor A as U*D*U^T (upper triangular)
    int k = nn - 1;
    while (k >= 0) {
      int kstep = 1;

      // Find maximum off-diagonal in column k
      int imax = 0;
      float colmax = 0.0f;
      for (int i = 0; i < k; i++) {
        float absval = ABS(a[i + k * ldaa]);
        if (absval > colmax) {
          colmax = absval;
          imax = i;
        }
      }

      float absakk = ABS(a[k + k * ldaa]);

      if (MAX(absakk, colmax) == 0.0f) {
        // Column k is zero - singular
        ipiv[k] = k;
        *info = (*info == 0) ? k + 1 : *info;
      } else {
        // Rook pivoting: check if 1x1 or 2x2 pivot
        if (absakk >= alpha * colmax) {
          // 1x1 pivot
          kstep = 1;
          ipiv[k] = k;
        } else {
          // Check row imax for rook pivoting
          int jmax = imax;
          float rowmax = 0.0f;
          for (int j = imax + 1; j <= k; j++) {
            float absval = ABS(a[imax + j * ldaa]);
            if (absval > rowmax) {
              rowmax = absval;
              jmax = j;
            }
          }

          if (imax > 0) {
            for (int j = 0; j < imax; j++) {
              float absval = ABS(a[j + imax * ldaa]);
              if (absval > rowmax) {
                rowmax = absval;
                jmax = j;
              }
            }
          }

          if (ABS(a[imax + imax * ldaa]) >= alpha * rowmax) {
            // 1x1 pivot with interchange
            kstep = 1;
            sswap_row_col(nn, a, ldaa, k, imax);
            ipiv[k] = imax;
          } else if (absakk >= alpha * colmax * (colmax / rowmax)) {
            // 1x1 pivot without interchange
            kstep = 1;
            ipiv[k] = k;
          } else {
            // 2x2 pivot
            kstep = 2;
            if (imax != k - 1) {
              sswap_row_col(nn, a, ldaa, k - 1, imax);
            }
            ipiv[k] = -imax - 1;
            ipiv[k - 1] = -imax - 1;
          }
        }

        // Perform the elimination
        if (kstep == 1) {
          float d11 = a[k + k * ldaa];
          if (ABS(d11) > 1e-30f) {
            float d11inv = 1.0f / d11;
            for (int j = 0; j < k; j++) {
              a[j + k * ldaa] *= d11inv;
              float wkj = a[j + k * ldaa];
              for (int i = 0; i <= j; i++) {
                a[i + j * ldaa] -= wkj * a[i + k * ldaa];
              }
            }
          }
        } else {
          // 2x2 pivot
          if (k >= 2) {
            float d21 = a[k - 1 + k * ldaa];
            float d11 = a[k + k * ldaa] / d21;
            float d22 = a[k - 1 + (k - 1) * ldaa] / d21;
            float t = 1.0f / (d11 * d22 - 1.0f);
            d21 = t / d21;

            for (int j = 0; j < k - 1; j++) {
              float wk = d21 * (d11 * a[j + (k - 1) * ldaa] - a[j + k * ldaa]);
              float wkm1 =
                  d21 * (d22 * a[j + k * ldaa] - a[j + (k - 1) * ldaa]);

              for (int i = 0; i <= j; i++) {
                a[i + j * ldaa] -=
                    (a[i + k * ldaa] * wk + a[i + (k - 1) * ldaa] * wkm1);
              }
              a[j + k * ldaa] = wk;
              a[j + (k - 1) * ldaa] = wkm1;
            }
          }
        }
      }

      k -= kstep;
    }
  } else {
    // Factor A as L*D*L^T (lower triangular)
    int k = 0;
    while (k < nn) {
      int kstep = 1;

      // Find maximum off-diagonal in column k
      int imax = k;
      float colmax = 0.0f;
      for (int i = k + 1; i < nn; i++) {
        float absval = ABS(a[i + k * ldaa]);
        if (absval > colmax) {
          colmax = absval;
          imax = i;
        }
      }

      float absakk = ABS(a[k + k * ldaa]);

      if (MAX(absakk, colmax) == 0.0f) {
        // Column k is zero
        ipiv[k] = k;
        *info = (*info == 0) ? k + 1 : *info;
        kstep = 1;
      } else {
        if (absakk >= alpha * colmax) {
          // 1x1 pivot
          kstep = 1;
          ipiv[k] = k;
        } else {
          // Rook pivoting search
          int jmax = imax;
          float rowmax = 0.0f;
          for (int j = k; j < imax; j++) {
            float absval = ABS(a[imax + j * ldaa]);
            if (absval > rowmax) {
              rowmax = absval;
              jmax = j;
            }
          }
          if (imax < nn - 1) {
            for (int j = imax + 1; j < nn; j++) {
              float absval = ABS(a[j + imax * ldaa]);
              if (absval > rowmax) {
                rowmax = absval;
                jmax = j;
              }
            }
          }

          if (ABS(a[imax + imax * ldaa]) >= alpha * rowmax) {
            // 1x1 pivot with swap
            kstep = 1;
            sswap_row_col(nn, a, ldaa, k, imax);
            ipiv[k] = imax;
          } else if (absakk >= alpha * colmax * (colmax / rowmax)) {
            // 1x1 pivot
            kstep = 1;
            ipiv[k] = k;
          } else {
            // 2x2 pivot
            kstep = 2;
            if (imax != k + 1) {
              sswap_row_col(nn, a, ldaa, k + 1, imax);
            }
            ipiv[k] = -imax - 1;
            ipiv[k + 1] = -imax - 1;
          }
        }

        // Elimination
        if (kstep == 1) {
          float d11 = a[k + k * ldaa];
          if (ABS(d11) > 1e-30f) {
            float d11inv = 1.0f / d11;
            for (int i = k + 1; i < nn; i++) {
              a[i + k * ldaa] *= d11inv;
              float wki = a[i + k * ldaa];
              for (int j = k + 1; j <= i; j++) {
                a[i + j * ldaa] -= wki * a[j + k * ldaa];
              }
            }
          }
        } else {
          // 2x2 elimination
          if (k < nn - 2) {
            float d21 = a[k + 1 + k * ldaa];
            float d11 = a[k + 1 + (k + 1) * ldaa] / d21;
            float d22 = a[k + k * ldaa] / d21;
            float t = 1.0f / (d11 * d22 - 1.0f);
            d21 = t / d21;

            for (int i = k + 2; i < nn; i++) {
              float wk = d21 * (d11 * a[i + k * ldaa] - a[i + (k + 1) * ldaa]);
              float wkp1 =
                  d21 * (d22 * a[i + (k + 1) * ldaa] - a[i + k * ldaa]);

              for (int j = k; j <= k + 1; j++) {
                a[i + j * ldaa] -=
                    (j == k ? wk : wkp1) * a[j == k ? k : k + 1 + k * ldaa];
              }
              a[i + k * ldaa] = wk;
              a[i + (k + 1) * ldaa] = wkp1;
            }
          }
        }
      }

      k += kstep;
    }
  }
}

/* ssytrf_rook: no-underscore C alias for Fortran-convention ssytrf_rook_ */
FBR_EXPORT void ssytrf_rook(const char *uplo, const int *n, float *a, const int *lda,
                  int *ipiv, float *work, const int *lwork, int *info) {
    ssytrf_rook_(uplo, n, a, lda, ipiv, work, lwork, info);
}
