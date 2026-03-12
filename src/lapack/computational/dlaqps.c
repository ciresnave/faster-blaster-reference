/* Simplified panel factorization with column pivoting (double) */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <string.h>

static double d_householder_panel(int len, double *x, int inc, double *tau) {
  if (len <= 1) {
    *tau = 0.0;
    return x[0];
  }
  double x0 = x[0];
  double norm2 = 0.0;
  for (int i = 1; i < len; i++)
    norm2 += x[i * inc] * x[i * inc];
  if (norm2 == 0.0) {
    *tau = 0.0;
    return x0;
  }
  double beta = -copysign(sqrt(norm2 + x0 * x0), x0);
  *tau = (beta - x0) / beta;
  double scale = 1.0 / (x0 - beta);
  for (int i = 1; i < len; i++)
    x[i * inc] *= scale;
  x[0] = beta;
  return beta;
}

LAPACK_KERNEL FBR_EXPORT void dlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda,
             int *jpvt, double *tau, double *vn1, double *vn2, double *auxv,
             double *f, int *ldf, int *info) {
  int m_val = *m;
  int n_val = *n;
  int off = *offset;
  int nb_val = *nb;
  int lda_val = *lda;
  *info = 0;

  if (m_val < 0) {
    *info = -1;
    return;
  }
  if (n_val < 0) {
    *info = -2;
    return;
  }
  if (lda_val < (m_val > 1 ? m_val : 1)) {
    *info = -6;
    return;
  }

  int cols = n_val - off;
  int max_k = (nb_val < cols) ? nb_val : cols;
  *kb = max_k;
  if (max_k <= 0)
    return;

  for (int j = off; j < n_val; j++) {
    if (jpvt[j] <= 0)
      jpvt[j] = j + 1;
    double norm2 = 0.0;
    for (int i = off; i < m_val; i++) {
      double v = a[i + j * lda_val];
      norm2 += v * v;
    }
    vn1[j] = vn2[j] = sqrt(norm2);
  }

  for (int k = 0; k < max_k; k++) {
    int col = off + k;
    int pvt = col;
    double best = vn1[col];
    for (int j = col + 1; j < n_val; j++) {
      if (vn1[j] > best) {
        best = vn1[j];
        pvt = j;
      }
    }
    if (pvt != col) {
      for (int i = 0; i < m_val; i++) {
        double tmp = a[i + col * lda_val];
        a[i + col * lda_val] = a[i + pvt * lda_val];
        a[i + pvt * lda_val] = tmp;
      }
      int tmpi = jpvt[col];
      jpvt[col] = jpvt[pvt];
      jpvt[pvt] = tmpi;
      double tmpn = vn1[col];
      vn1[col] = vn1[pvt];
      vn1[pvt] = tmpn;
      tmpn = vn2[col];
      vn2[col] = vn2[pvt];
      vn2[pvt] = tmpn;
    }

    int rows = m_val - col;
    double *colptr = &a[col + col * lda_val];
    d_householder_panel(rows, colptr, 1, &tau[col]);

    for (int j = col + 1; j < n_val; j++) {
      double dot = a[col + j * lda_val];
      for (int i = 1; i < rows; i++)
        dot += colptr[i] * a[col + i + j * lda_val];
      double factor = tau[col] * dot;
      a[col + j * lda_val] -= factor;
      for (int i = 1; i < rows; i++)
        a[col + i + j * lda_val] -= factor * colptr[i];

      double norm2 = 0.0;
      for (int i = col + 1; i < m_val; i++) {
        double v = a[i + j * lda_val];
        norm2 += v * v;
      }
      vn1[j] = vn2[j] = sqrt(norm2);
    }
  }
}

/* dlaqps: no-underscore C alias for Fortran-convention dlaqps_ */
FBR_EXPORT void dlaqps(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda,
             int *jpvt, double *tau, double *vn1, double *vn2, double *auxv,
             double *f, int *ldf, int *info) {
    dlaqps_(m, n, offset, nb, kb, a, lda, jpvt, tau, vn1, vn2, auxv, f, ldf, info);
}
