/* Simplified QR factorization with column pivoting (unblocked) */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static float s_householder(int len, float *x, int inc, float *tau) {
  /* Generate Householder reflector for vector x (length len, stride inc). */
  if (len <= 1) {
    *tau = 0.0f;
    return x[0];
  }

  float x0 = x[0];
  double norm2 = 0.0;
  for (int i = 1; i < len; i++) {
    float v = x[i * inc];
    norm2 += (double)v * (double)v;
  }

  if (norm2 == 0.0) {
    *tau = 0.0f;
    return x0;
  }

  float beta = (float)(-copysign(sqrt(norm2 + (double)x0 * (double)x0), x0));
  *tau = (beta - x0) / beta;
  float scale = 1.0f / (x0 - beta);
  for (int i = 1; i < len; i++) {
    x[i * inc] *= scale;
  }
  x[0] = beta;
  return beta;
}

LAPACK_KERNEL FBR_EXPORT void sgeqp3_(const int *m, const int *n, float *A, const int *lda, int *jpvt,
             float *tau, float *work, const int *lwork, int *info) {
  int m_val = *m;
  int n_val = *n;
  int lda_val = *lda;
  int lwork_val = *lwork;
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
    *info = -4;
    return;
  }
  if (lwork_val == -1) {
      work[0] = (float)(n_val > 0 ? n_val : 1);
      return;
  }
  if (lwork_val < (n_val > 0 ? n_val : 1)) {
      *info = -8;
      return;
  }
  if (m_val == 0 || n_val == 0)
    return;

  /* Initialize pivot indices if negative (free columns). */
  for (int j = 0; j < n_val; j++) {
    if (jpvt[j] <= 0)
      jpvt[j] = j + 1;
  }

  /* Compute initial column norms. */
  for (int j = 0; j < n_val; j++) {
    double norm2 = 0.0;
    for (int i = 0; i < m_val; i++) {
      float v = A[i + j * lda_val];
      norm2 += (double)v * (double)v;
    }
    work[j] = (float)sqrt(norm2);
  }

  int kmax = (m_val < n_val) ? m_val : n_val;
  for (int k = 0; k < kmax; k++) {
    /* Pivot: choose column with largest norm. */
    int pvt = k;
    float best = work[k];
    for (int j = k + 1; j < n_val; j++) {
      if (work[j] > best) {
        best = work[j];
        pvt = j;
      }
    }

    if (pvt != k) {
      for (int i = 0; i < m_val; i++) {
        float tmp = A[i + k * lda_val];
        A[i + k * lda_val] = A[i + pvt * lda_val];
        A[i + pvt * lda_val] = tmp;
      }
      int tmpi = jpvt[k];
      jpvt[k] = jpvt[pvt];
      jpvt[pvt] = tmpi;
      float tmpn = work[k];
      work[k] = work[pvt];
      work[pvt] = tmpn;
    }

    /* Generate Householder for column k. */
    int rows = m_val - k;
    float *colk = &A[k + k * lda_val];
    s_householder(rows, colk, 1, &tau[k]);

    /* Apply reflector to trailing columns. */
    if (k < n_val - 1) {
      float v0 = 1.0f;
      for (int j = k + 1; j < n_val; j++) {
        float dot = A[k + j * lda_val];
        for (int i = 1; i < rows; i++) {
          dot += colk[i] * A[k + i + j * lda_val];
        }
        float factor = tau[k] * dot;
        A[k + j * lda_val] -= factor * v0;
        for (int i = 1; i < rows; i++) {
          A[k + i + j * lda_val] -= factor * colk[i];
        }
      }
    }
    /* Update norms crudely. */
    for (int j = k + 1; j < n_val; j++) {
      double norm2 = 0.0;
      for (int i = k + 1; i < m_val; i++) {
        float v = A[i + j * lda_val];
        norm2 += (double)v * (double)v;
      }
      work[j] = (float)sqrt(norm2);
    }
  }
}
