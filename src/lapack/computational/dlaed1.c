/* dlaed1 - Reference fallback for rank-one symmetric updates */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static int fb_dlaed1_jacobi(int n, double *a, int lda, double *d, double *v, int ldv) {
  const int max_sweeps = 100;
  const double eps = 2.2204460492503131e-16;

  for (int col = 0; col < n; ++col) {
    for (int row = 0; row < n; ++row) {
      v[row + (col * ldv)] = (row == col) ? 1.0 : 0.0;
    }
  }

  for (int sweep = 0; sweep < max_sweeps; ++sweep) {
    double off = 0.0;
    for (int col = 1; col < n; ++col) {
      for (int row = 0; row < col; ++row) {
        off += fabs(a[row + (col * lda)]);
      }
    }
    if (off < eps) {
      break;
    }

    for (int p = 0; p < n - 1; ++p) {
      for (int q_index = p + 1; q_index < n; ++q_index) {
        double apq = a[p + (q_index * lda)];
        if (fabs(apq) < eps * eps) {
          continue;
        }

        double app = a[p + (p * lda)];
        double aqq = a[q_index + (q_index * lda)];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? 1.0 / (tau + sqrt(1.0 + (tau * tau)))
                    : 1.0 / (tau - sqrt(1.0 + (tau * tau)));
        double c = 1.0 / sqrt(1.0 + (t * t));
        double s = t * c;

        a[p + (p * lda)] = app - (t * apq);
        a[q_index + (q_index * lda)] = aqq + (t * apq);
        a[p + (q_index * lda)] = 0.0;
        a[q_index + (p * lda)] = 0.0;

        for (int row = 0; row < n; ++row) {
          if (row != p && row != q_index) {
            double arp = a[row + (p * lda)];
            double arq = a[row + (q_index * lda)];
            a[row + (p * lda)] = (c * arp) - (s * arq);
            a[p + (row * lda)] = a[row + (p * lda)];
            a[row + (q_index * lda)] = (s * arp) + (c * arq);
            a[q_index + (row * lda)] = a[row + (q_index * lda)];
          }
        }

        for (int row = 0; row < n; ++row) {
          double vrp = v[row + (p * ldv)];
          double vrq = v[row + (q_index * ldv)];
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
      double tmp = d[i];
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

LAPACK_KERNEL FBR_EXPORT void dlaed1_(int *n, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt,
                    double *work, int *iwork, int *info) {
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

  double *z = (double *)malloc(sizeof(double) * (size_t)n_value);
  double *matrix = (double *)malloc(sizeof(double) * (size_t)n_value * (size_t)n_value);
  double *eigenvectors = (double *)malloc(sizeof(double) * (size_t)n_value * (size_t)n_value);
  double *q_input = (double *)malloc(sizeof(double) * (size_t)ldq_value * (size_t)n_value);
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
      matrix[row + (col * n_value)] = ((row == col) ? d[row] : 0.0) + ((*rho) * z[row] * z[col]);
    }
  }

  if (fb_dlaed1_jacobi(n_value, matrix, n_value, d, eigenvectors, n_value) != 0) {
    free(z);
    free(matrix);
    free(eigenvectors);
    free(q_input);
    *info = 1;
    return;
  }

  for (int col = 0; col < n_value; ++col) {
    for (int row = 0; row < n_value; ++row) {
      double sum = 0.0;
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
