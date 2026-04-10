/* slaed0 - Reference fallback for tridiagonal eigensystems */
#include <stdint.h>
#include <blas_reference.h>
#include <stdlib.h>

static void fb_slaed0_sort(int n, float *d, float *z, int ldz) {
  for (int i = 0; i < n - 1; ++i) {
    int min_index = i;
    float min_value = d[i];

    for (int j = i + 1; j < n; ++j) {
      if (d[j] < min_value) {
        min_index = j;
        min_value = d[j];
      }
    }

    if (min_index != i) {
      d[min_index] = d[i];
      d[i] = min_value;

      for (int row = 0; row < n; ++row) {
                float tmp = z[row + (i * ldz)];
                z[row + (i * ldz)] = z[row + (min_index * ldz)];
                z[row + (min_index * ldz)] = tmp;
      }
    }
  }
}

LAPACK_KERNEL FBR_EXPORT void slaed0_(int *icompq, int *qsiz, int *n, float *d, float *e, float *q, int *ldq,
                    float *qstore, int *ldqs, float *work, int *iwork, int *info) {
  (void)iwork;

  const int n_value = *n;
  const int ldq_value = *ldq;
  const int ldqs_value = *ldqs;

  *info = 0;
  if (*icompq < 0 || *icompq > 2) {
    *info = -1;
    return;
  }
  if (*icompq == 1 && *qsiz < n_value) {
    *info = -2;
    return;
  }
  if (n_value < 0) {
    *info = -3;
    return;
  }
  if (ldq_value < (n_value > 1 ? n_value : 1)) {
    *info = -7;
    return;
  }
  if (ldqs_value < (n_value > 1 ? n_value : 1)) {
    *info = -9;
    return;
  }
  if (n_value == 0) {
    return;
  }
  if (n_value == 1) {
    if (*icompq == 2) {
      q[0] = 1.0F;
    } else if (*icompq == 1) {
      qstore[0] = 1.0F;
    }
    return;
  }

  char compz = 'I';
  float *e_work = (float *)malloc(sizeof(float) * (size_t)n_value);
  if (e_work == NULL) {
    *info = -100;
    return;
  }
  for (int i = 0; i < n_value - 1; ++i) {
    e_work[i] = e[i];
  }
  e_work[n_value - 1] = 0.0F;

  if (*icompq == 1) {
    for (int col = 0; col < n_value; ++col) {
      for (int row = 0; row < n_value; ++row) {
                qstore[row + (col * ldqs_value)] = (row == col) ? 1.0F : 0.0F;
      }
    }

    ssteqr_(&compz, n, d, e_work, qstore, ldqs, work, info);
    if (*info != 0) {
      free(e_work);
      return;
    }

    fb_slaed0_sort(n_value, d, qstore, ldqs_value);

    float *result = (float *)malloc(sizeof(float) * (size_t)(*qsiz) * (size_t)n_value);
    if (result == NULL) {
      free(e_work);
      *info = -100;
      return;
    }

    for (int col = 0; col < n_value; ++col) {
      for (int row = 0; row < *qsiz; ++row) {
        float sum = 0.0F;
        for (int inner = 0; inner < n_value; ++inner) {
          sum += q[row + (inner * ldq_value)] * qstore[inner + (col * ldqs_value)];
        }
        result[row + (col * (*qsiz))] = sum;
      }
    }

    for (int col = 0; col < n_value; ++col) {
      for (int row = 0; row < *qsiz; ++row) {
        q[row + (col * ldq_value)] = result[row + (col * (*qsiz))];
      }
    }

    free(result);
    free(e_work);
    return;
  }

  ssteqr_(&compz, n, d, e_work, q, ldq, work, info);
  if (*info != 0) {
    free(e_work);
    return;
  }

  fb_slaed0_sort(n_value, d, q, ldq_value);
  free(e_work);
}
