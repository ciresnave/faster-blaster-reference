/* GE with pivot */
#include <blas_reference.h>
#include <stdlib.h>

/**
 * SGEJP - General matrix with column pivoting
 *
 * Performs column pivoting on a general matrix, reordering columns
 * to improve numerical stability.
 *
 * Algorithm: Column norm-based pivoting strategy.
 */

#include <float.h>
#include <math.h>

extern void sswap_(int *, float *, int *, float *, int *);
extern float snrm2_(int *, float *, int *);

LAPACK_KERNEL void sgejp_(int *m, int *n, float *a, int *lda, int *piv, int *info) {
  int m_val = *m, n_val = *n, lda_val = *lda;
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*lda < m_val) {
    *info = -4;
    return;
  }

  *info = 0;

  /* Initialize pivot array */
  for (int i = 0; i < n_val; i++) {
    piv[i] = i + 1;
  }

  if (m_val == 0 || n_val == 0)
    return;

  /* Compute column norms */
  float *norms = (float *)malloc(n_val * sizeof(float));
  if (!norms) {
    *info = -100;
    return;
  }

  int inc = 1;
  for (int j = 0; j < n_val; j++) {
    norms[j] = snrm2_(&m_val, &a[j * lda_val], &inc);
  }

  /* Pivoting: swap columns to bring largest norm to front */
  for (int k = 0; k < n_val - 1; k++) {
    /* Find column with maximum norm */
    int pvt = k;
    float maxnorm = norms[k];

    for (int j = k + 1; j < n_val; j++) {
      if (norms[j] > maxnorm) {
        maxnorm = norms[j];
        pvt = j;
      }
    }

    /* Swap columns if needed */
    if (pvt != k) {
      sswap_(&m_val, &a[k * lda_val], &inc, &a[pvt * lda_val], &inc);

      /* Swap pivot indices */
      int temp = piv[k];
      piv[k] = piv[pvt];
      piv[pvt] = temp;

      /* Swap norms */
      float tempf = norms[k];
      norms[k] = norms[pvt];
      norms[pvt] = tempf;
    }
  }

  free(norms);
}

