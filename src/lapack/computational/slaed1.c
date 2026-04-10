/* slaed1 - Reference fallback for rank-one symmetric updates */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static int fb_slaed1_jacobi(int n, float *a, int lda, float *d, float *v, int ldv) {
  const int max_sweeps = 100;
  const float eps = 1.19209e-7F;

  for (int col = 0; col < n; ++col) {
    for (int row = 0; row < n; ++row) {
      v[row + (col * ldv)] = (row == col) ? 1.0F : 0.0F;
    }
  }

  for (int sweep = 0; sweep < max_sweeps; ++sweep) {
    float off = 0.0F;
    for (int col = 1; col < n; ++col) {
      for (int row = 0; row < col; ++row) {
        off += fabsf(a[row + (col * lda)]);
      }
    }
    if (off < eps) {
      break;
    }

    for (int p = 0; p < n - 1; ++p) {
      for (int q_index = p + 1; q_index < n; ++q_index) {
        float apq = a[p + (q_index * lda)];
        if (fabsf(apq) < eps * eps) {
          continue;
        }

        float app = a[p + (p * lda)];
        float aqq = a[q_index + (q_index * lda)];
        float tau = (aqq - app) / (2.0F * apq);
        float t = (tau >= 0.0F) ? 1.0F / (tau + sqrtf(1.0F + (tau * tau)))
                     : 1.0F / (tau - sqrtf(1.0F + (tau * tau)));
        float c = 1.0F / sqrtf(1.0F + (t * t));
        float s = t * c;

        a[p + (p * lda)] = app - (t * apq);
        a[q_index + (q_index * lda)] = aqq + (t * apq);
        a[p + (q_index * lda)] = 0.0F;
        a[q_index + (p * lda)] = 0.0F;

        for (int row = 0; row < n; ++row) {
          if (row != p && row != q_index) {
            float arp = a[row + (p * lda)];
            float arq = a[row + (q_index * lda)];
            a[row + (p * lda)] = (c * arp) - (s * arq);
            a[p + (row * lda)] = a[row + (p * lda)];
            a[row + (q_index * lda)] = (s * arp) + (c * arq);
            a[q_index + (row * lda)] = a[row + (q_index * lda)];
          }
        }

        for (int row = 0; row < n; ++row) {
          float vrp = v[row + (p * ldv)];
          float vrq = v[row + (q_index * ldv)];
          v[row + (p * ldv)] = (c * vrp) - (s * vrq);
          v[row + (q_index * ldv)] = (s * vrp) + (c * vrq);
        }
      }
    }
  }

  for (int i = 0; i < n; ++i) {
    d[i] = a[i + (i * lda)];
  }

  for (int i = 0; i < n - 1; ++i) {
    int min_index = i;
    for (int j = i + 1; j < n; ++j) {
      if (d[j] < d[min_index]) {
        min_index = j;
      }
    }
    if (min_index != i) {
      float tmp = d[i];
      d[i] = d[min_index];
      d[min_index] = tmp;
      for (int row = 0; row < n; ++row) {
        tmp = v[row + (i * ldv)];
        v[row + (i * ldv)] = v[row + (min_index * ldv)];
        v[row + (min_index * ldv)] = tmp;
      }
    }
  }

  return 0;
}

LAPACK_KERNEL FBR_EXPORT void slaed1_(int *n, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt,
                    float *work, int *iwork, int *info) {
  (void)work;
  (void)iwork;

  const int n_value = *n;
  const int ldq_value = *ldq;

  *info = 0;
  if (n_value < 0) {
    *info = -1;
    return;
  }
  if (ldq_value < (n_value > 1 ? n_value : 1)) {
    *info = -4;
    return;
  }
  if (((n_value / 2) < *cutpnt) || ((n_value > 1 ? 1 : 0) > *cutpnt)) {
    *info = -7;
    return;
  }
  if (n_value == 0) {
    return;
  }

  float *z = (float *)malloc(sizeof(float) * (size_t)n_value);
  float *matrix = (float *)malloc(sizeof(float) * (size_t)n_value * (size_t)n_value);
  float *eigenvectors = (float *)malloc(sizeof(float) * (size_t)n_value * (size_t)n_value);
  float *q_input = (float *)malloc(sizeof(float) * (size_t)ldq_value * (size_t)n_value);
  if (z == NULL || matrix == NULL || eigenvectors == NULL || q_input == NULL) {
    free(z);
    free(matrix);
    free(eigenvectors);
    free(q_input);
    *info = -100;
    return;
  }

  for (int col = 0; col < n_value; ++col) {
    for (int row = 0; row < ldq_value; ++row) {
      q_input[row + (col * ldq_value)] = q[row + (col * ldq_value)];
    }
  }

  for (int i = 0; i < *cutpnt; ++i) {
    z[i] = q_input[(*cutpnt - 1) + (i * ldq_value)];
  }
  for (int i = *cutpnt; i < n_value; ++i) {
    z[i] = q_input[*cutpnt + (i * ldq_value)];
  }

  for (int col = 0; col < n_value; ++col) {
    for (int row = 0; row < n_value; ++row) {
      matrix[row + (col * n_value)] = ((row == col) ? d[row] : 0.0F) + ((*rho) * z[row] * z[col]);
    }
  }

  if (fb_slaed1_jacobi(n_value, matrix, n_value, d, eigenvectors, n_value) != 0) {
    free(z);
    free(matrix);
    free(eigenvectors);
    free(q_input);
    *info = 1;
    return;
  }

  for (int col = 0; col < n_value; ++col) {
    for (int row = 0; row < n_value; ++row) {
      float sum = 0.0F;
      for (int inner = 0; inner < n_value; ++inner) {
        sum += q_input[row + (inner * ldq_value)] * eigenvectors[inner + (col * n_value)];
      }
      q[row + (col * ldq_value)] = sum;
    }
  }

  for (int i = 0; i < n_value; ++i) {
    indxq[i] = i + 1;
  }

  free(z);
  free(matrix);
  free(eigenvectors);
  free(q_input);
}
