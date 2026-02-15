/* slaqps */
LAPACK_KERNEL void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a, int *lda,
             int *jpvt, float *tau, float *vn1, float *vn2, float *auxv,
             float *f, int *ldf, int *info) {
  int m_val = *m;
  int n_val = *n;
  int nb_val = *nb;
  int lda_val = *lda;
  int ldf_val = *ldf;
  int j;

  *info = 0;
  if (m_val < 0) {
    *info = -1;
  } else if (n_val < 0) {
    *info = -2;
  } else if (lda_val < m_val) {
    *info = -6;
  }

  if (*info != 0)
    return;

/* Simplified panel factorization with column pivoting (unblocked helper for
 * GEQP3) */
#include <math.h>
#include <string.h>

  static float s_householder_panel(int len, float *x, int inc, float *tau) {
    if (len <= 1) {
      *tau = 0.0f;
      return x[0];
    }
    float x0 = x[0];
    double norm2 = 0.0;
    for (int i = 1; i < len; i++)
      norm2 += (double)x[i * inc] * (double)x[i * inc];
    if (norm2 == 0.0) {
      *tau = 0.0f;
      return x0;
    }
    float beta = (float)(-copysign(sqrt(norm2 + (double)x0 * (double)x0), x0));
    *tau = (beta - x0) / beta;
    float scale = 1.0f / (x0 - beta);
    for (int i = 1; i < len; i++)
      x[i * inc] *= scale;
    x[0] = beta;
    return beta;
  }

  void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a,
               int *lda, int *jpvt, float *tau, float *vn1, float *vn2,
               float *auxv, float *f, int *ldf, int *info) {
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

    /* Initialize pivot indices if needed and compute norms. */
    for (int j = off; j < n_val; j++) {
      if (jpvt[j] <= 0)
        jpvt[j] = j + 1;
      double norm2 = 0.0;
      for (int i = off; i < m_val; i++) {
        float v = a[i + j * lda_val];
        norm2 += (double)v * (double)v;
      }
      vn1[j] = vn2[j] = (float)sqrt(norm2);
    }

    for (int k = 0; k < max_k; k++) {
      int col = off + k;
      /* Pivot selection. */
      int pvt = col;
      float best = vn1[col];
      for (int j = col + 1; j < n_val; j++) {
        if (vn1[j] > best) {
          best = vn1[j];
          pvt = j;
        }
      }
      if (pvt != col) {
        for (int i = 0; i < m_val; i++) {
          float tmp = a[i + col * lda_val];
          a[i + col * lda_val] = a[i + pvt * lda_val];
          a[i + pvt * lda_val] = tmp;
        }
        int tmpi = jpvt[col];
        jpvt[col] = jpvt[pvt];
        jpvt[pvt] = tmpi;
        float tmpn = vn1[col];
        vn1[col] = vn1[pvt];
        vn1[pvt] = tmpn;
        tmpn = vn2[col];
        vn2[col] = vn2[pvt];
        vn2[pvt] = tmpn;
      }

      /* Householder on column col. */
      int rows = m_val - col;
      float *colptr = &a[col + col * lda_val];
      s_householder_panel(rows, colptr, 1, &tau[col]);

      /* Apply to remaining columns. */
      for (int j = col + 1; j < n_val; j++) {
        float dot = a[col + j * lda_val];
        for (int i = 1; i < rows; i++)
          dot += colptr[i] * a[col + i + j * lda_val];
        float factor = tau[col] * dot;
        a[col + j * lda_val] -= factor;
        for (int i = 1; i < rows; i++)
          a[col + i + j * lda_val] -= factor * colptr[i];

        /* Recompute norms cheaply */
        double norm2 = 0.0;
        for (int i = col + 1; i < m_val; i++) {
          float v = a[i + j * lda_val];
          norm2 += (double)v * (double)v;
        }
        vn1[j] = vn2[j] = (float)sqrt(norm2);
      }
    }
  }

