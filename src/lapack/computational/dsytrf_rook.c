/* DSYTRF_ROOK - Bunch-Kaufman factorization symmetric with rook pivoting
 * (double) */
#include <blas_reference.h>
#include <string.h>

#define ABS(x) (((x) >= 0) ? (x) : -(x))
#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))

static void dswap_row_col(int n, double *a, int lda, int i, int j) {
  if (i == j)
    return;
  for (int k = 0; k < n; k++) {
    double temp = a[i + k * lda];
    a[i + k * lda] = a[j + k * lda];
    a[j + k * lda] = temp;
  }
}

LAPACK_KERNEL FBR_EXPORT void dsytrf_rook_(const char *uplo, const int *n, double *a, const int *lda,
                  int *ipiv, double *work, const int *lwork, int *info) {
  int nn = *n;
  int ldaa = *lda;
  int upper = (uplo[0] == 'U' || uplo[0] == 'u');
  int lquery = (*lwork == -1);

  *info = 0;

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

  if (lquery) {
    work[0] = (double)nn;
    return;
  }

  if (nn == 0)
    return;

  const double alpha = (1.0 + sqrt(17.0)) / 8.0;

  if (upper) {
    int k = nn - 1;
    while (k >= 0) {
      int kstep = 1;
      int imax = 0;
      double colmax = 0.0;

      for (int i = 0; i < k; i++) {
        double absval = ABS(a[i + k * ldaa]);
        if (absval > colmax) {
          colmax = absval;
          imax = i;
        }
      }

      double absakk = ABS(a[k + k * ldaa]);

      if (MAX(absakk, colmax) == 0.0) {
        ipiv[k] = k;
        *info = (*info == 0) ? k + 1 : *info;
      } else {
        if (absakk >= alpha * colmax) {
          kstep = 1;
          ipiv[k] = k;
        } else {
          int jmax = imax;
          double rowmax = 0.0;

          for (int j = imax + 1; j <= k; j++) {
            double absval = ABS(a[imax + j * ldaa]);
            if (absval > rowmax) {
              rowmax = absval;
              jmax = j;
            }
          }

          if (imax > 0) {
            for (int j = 0; j < imax; j++) {
              double absval = ABS(a[j + imax * ldaa]);
              if (absval > rowmax) {
                rowmax = absval;
                jmax = j;
              }
            }
          }

          if (ABS(a[imax + imax * ldaa]) >= alpha * rowmax) {
            kstep = 1;
            dswap_row_col(nn, a, ldaa, k, imax);
            ipiv[k] = imax;
          } else if (absakk >= alpha * colmax * (colmax / rowmax)) {
            kstep = 1;
            ipiv[k] = k;
          } else {
            kstep = 2;
            if (imax != k - 1) {
              dswap_row_col(nn, a, ldaa, k - 1, imax);
            }
            ipiv[k] = -imax - 1;
            ipiv[k - 1] = -imax - 1;
          }
        }

        if (kstep == 1) {
          double d11 = a[k + k * ldaa];
          if (ABS(d11) > 1e-30) {
            double d11inv = 1.0 / d11;
            for (int j = 0; j < k; j++) {
              a[j + k * ldaa] *= d11inv;
              double wkj = a[j + k * ldaa];
              for (int i = 0; i <= j; i++) {
                a[i + j * ldaa] -= wkj * a[i + k * ldaa];
              }
            }
          }
        } else {
          if (k >= 2) {
            double d21 = a[k - 1 + k * ldaa];
            double d11 = a[k + k * ldaa] / d21;
            double d22 = a[k - 1 + (k - 1) * ldaa] / d21;
            double t = 1.0 / (d11 * d22 - 1.0);
            d21 = t / d21;

            for (int j = 0; j < k - 1; j++) {
              double wk = d21 * (d11 * a[j + (k - 1) * ldaa] - a[j + k * ldaa]);
              double wkm1 =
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
    int k = 0;
    while (k < nn) {
      int kstep = 1;
      int imax = k;
      double colmax = 0.0;

      for (int i = k + 1; i < nn; i++) {
        double absval = ABS(a[i + k * ldaa]);
        if (absval > colmax) {
          colmax = absval;
          imax = i;
        }
      }

      double absakk = ABS(a[k + k * ldaa]);

      if (MAX(absakk, colmax) == 0.0) {
        ipiv[k] = k;
        *info = (*info == 0) ? k + 1 : *info;
        kstep = 1;
      } else {
        if (absakk >= alpha * colmax) {
          kstep = 1;
          ipiv[k] = k;
        } else {
          int jmax = imax;
          double rowmax = 0.0;

          for (int j = k; j < imax; j++) {
            double absval = ABS(a[imax + j * ldaa]);
            if (absval > rowmax) {
              rowmax = absval;
              jmax = j;
            }
          }

          if (imax < nn - 1) {
            for (int j = imax + 1; j < nn; j++) {
              double absval = ABS(a[j + imax * ldaa]);
              if (absval > rowmax) {
                rowmax = absval;
                jmax = j;
              }
            }
          }

          if (ABS(a[imax + imax * ldaa]) >= alpha * rowmax) {
            kstep = 1;
            dswap_row_col(nn, a, ldaa, k, imax);
            ipiv[k] = imax;
          } else if (absakk >= alpha * colmax * (colmax / rowmax)) {
            kstep = 1;
            ipiv[k] = k;
          } else {
            kstep = 2;
            if (imax != k + 1) {
              dswap_row_col(nn, a, ldaa, k + 1, imax);
            }
            ipiv[k] = -imax - 1;
            ipiv[k + 1] = -imax - 1;
          }
        }

        if (kstep == 1) {
          double d11 = a[k + k * ldaa];
          if (ABS(d11) > 1e-30) {
            double d11inv = 1.0 / d11;
            for (int i = k + 1; i < nn; i++) {
              a[i + k * ldaa] *= d11inv;
              double wki = a[i + k * ldaa];
              for (int j = k + 1; j <= i; j++) {
                a[i + j * ldaa] -= wki * a[j + k * ldaa];
              }
            }
          }
        } else {
          if (k < nn - 2) {
            double d21 = a[k + 1 + k * ldaa];
            double d11 = a[k + 1 + (k + 1) * ldaa] / d21;
            double d22 = a[k + k * ldaa] / d21;
            double t = 1.0 / (d11 * d22 - 1.0);
            d21 = t / d21;

            for (int i = k + 2; i < nn; i++) {
              double wk = d21 * (d11 * a[i + k * ldaa] - a[i + (k + 1) * ldaa]);
              double wkp1 =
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

/* dsytrf_rook: no-underscore C alias for Fortran-convention dsytrf_rook_ */
FBR_EXPORT void dsytrf_rook(const char *uplo, const int *n, double *a, const int *lda,
                  int *ipiv, double *work, const int *lwork, int *info) {
    dsytrf_rook_(uplo, n, a, lda, ipiv, work, lwork, info);
}
