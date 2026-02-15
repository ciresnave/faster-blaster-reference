/* GE with pivot */
#include <blas_reference.h>

/**
 * DGEJP - General matrix with column pivoting
 *
 * Performs column pivoting on a general matrix, reordering columns
 * to improve numerical stability.
 *
 * Algorithm: Column norm-based pivoting strategy.
 */

#include "../../../include/blas_attributes.h"
#include <math.h>
#include <stdlib.h>

extern void dswap_(int *, double *, int *, double *, int *);
extern double dnrm2_(int *, double *, int *);

LAPACK_KERNEL void dgejp_(int *m, int *n, double *a, int *lda, int *piv, int *info) {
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
  double *norms = (double *)malloc(n_val * sizeof(double));
  if (!norms) {
    *info = -100;
    return;
  }

  int inc = 1;
  for (int j = 0; j < n_val; j++) {
    norms[j] = dnrm2_(&m_val, &a[j * lda_val], &inc);
  }

  /* Pivoting: swap columns to bring largest norm to front */
  for (int k = 0; k < n_val - 1; k++) {
    /* Find column with maximum norm */
    int pvt = k;
    double maxnorm = norms[k];

    for (int j = k + 1; j < n_val; j++) {
      if (norms[j] > maxnorm) {
        maxnorm = norms[j];
        pvt = j;
      }
    }

    /* Swap columns if needed */
    if (pvt != k) {
      dswap_(&m_val, &a[k * lda_val], &inc, &a[pvt * lda_val], &inc);

      /* Swap pivot indices */
      int temp = piv[k];
      piv[k] = piv[pvt];
      piv[pvt] = temp;

      /* Swap norms */
      double tempf = norms[k];
      norms[k] = norms[pvt];
      norms[pvt] = tempf;
    }
  }

  free(norms);
}

