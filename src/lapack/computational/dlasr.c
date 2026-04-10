/* Apply Givens */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"

/* DLASR - Apply sequence of plane rotations to matrix (double precision)
   SIDE: 'L' apply from left, 'R' apply from right
   PIVOT: 'V' variable, 'T' top, 'B' bottom
   DIRECT: 'F' forward, 'B' backward
   M: Number of rows
   N: Number of columns
   C: Cosines
   S: Sines
   A: Matrix
   LDA: Leading dimension
*/
LAPACK_KERNEL FBR_EXPORT void dlasr_(const char *side, const char *pivot, const char *direct,
            const int *m, const int *n, const double *c, const double *s,
            double *a, const int *lda) {
  int m_val = *m;
  int n_val = *n;
  int lda_val = *lda;
  char side_val = side[0];
  char pivot_val = pivot[0];
  char direct_val = direct[0];

  if (m_val <= 0 || n_val <= 0) {
      return;
  }

  if (side_val == 'L') {
      if (m_val <= 1) {
          return;
      }

      if (direct_val == 'F') {
          for (int i = 0; i < m_val - 1; ++i) {
              int i1;
              int i2;

              if (pivot_val == 'V') {
                  i1 = i;
                  i2 = i + 1;
              } else if (pivot_val == 'T') {
                  i1 = 0;
                  i2 = i + 1;
              } else if (pivot_val == 'B') {
                  i1 = i;
                  i2 = m_val - 1;
              } else {
                  return;
              }

              for (int j = 0; j < n_val; ++j) {
                  int idx1 = i1 + (j * lda_val);
                  int idx2 = i2 + (j * lda_val);
                  double a1 = a[idx1];
                  double a2 = a[idx2];
                  a[idx1] = (c[i] * a1) + (s[i] * a2);
                  a[idx2] = (c[i] * a2) - (s[i] * a1);
              }
          }
      } else if (direct_val == 'B') {
          for (int i = m_val - 2; i >= 0; --i) {
              int i1;
              int i2;

              if (pivot_val == 'V') {
                  i1 = i;
                  i2 = i + 1;
              } else if (pivot_val == 'T') {
                  i1 = 0;
                  i2 = i + 1;
              } else if (pivot_val == 'B') {
                  i1 = i;
                  i2 = m_val - 1;
              } else {
                  return;
              }

              for (int j = 0; j < n_val; ++j) {
                  int idx1 = i1 + (j * lda_val);
                  int idx2 = i2 + (j * lda_val);
                  double a1 = a[idx1];
                  double a2 = a[idx2];
                  a[idx1] = (c[i] * a1) + (s[i] * a2);
                  a[idx2] = (c[i] * a2) - (s[i] * a1);
              }
          }
      }

      return;
  }

  if (side_val != 'R') {
      return;
  }

  if (n_val <= 1) {
      return;
  }

  if (direct_val == 'F') {
      for (int j = 0; j < n_val - 1; ++j) {
          int j1;
          int j2;

          if (pivot_val == 'V') {
              j1 = j;
              j2 = j + 1;
          } else if (pivot_val == 'T') {
              j1 = 0;
              j2 = j + 1;
          } else if (pivot_val == 'B') {
              j1 = j;
              j2 = n_val - 1;
          } else {
              return;
          }

          for (int i = 0; i < m_val; ++i) {
              int idx1 = i + (j1 * lda_val);
              int idx2 = i + (j2 * lda_val);
              double a1 = a[idx1];
              double a2 = a[idx2];
              a[idx1] = (c[j] * a1) + (s[j] * a2);
              a[idx2] = (c[j] * a2) - (s[j] * a1);
          }
      }
  } else if (direct_val == 'B') {
      for (int j = n_val - 2; j >= 0; --j) {
          int j1;
          int j2;

          if (pivot_val == 'V') {
              j1 = j;
              j2 = j + 1;
          } else if (pivot_val == 'T') {
              j1 = 0;
              j2 = j + 1;
          } else if (pivot_val == 'B') {
              j1 = j;
              j2 = n_val - 1;
          } else {
              return;
          }

          for (int i = 0; i < m_val; ++i) {
              int idx1 = i + (j1 * lda_val);
              int idx2 = i + (j2 * lda_val);
              double a1 = a[idx1];
              double a2 = a[idx2];
              a[idx1] = (c[j] * a1) + (s[j] * a2);
              a[idx2] = (c[j] * a2) - (s[j] * a1);
          }
      }
  }
}
