/* sstev_order - Compute symmetric tridiagonal eigenvalues in sorted order
 * Wraps SSTEV and sorts eigenvalues/vectors by magnitude */
#include <blas_reference.h>
#include <math.h>
#include <string.h>

extern void sstev_(char *, int *, float *, float *, float *, int *, float *,
                   int *);

LAPACK_KERNEL void sstev_order_(char *jobz, int *n, float *d, float *e, float *z, int *ldz,
                  float *work, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*jobz != 'N' && *jobz != 'V') {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*ldz < 1 || (*jobz == 'V' && *ldz < *n)) {
    *info = -6;
    return;
  }
  if (*n == 0)
    return;

  /* Compute eigenvalues using SSTEV */
  sstev_(jobz, n, d, e, z, ldz, work, info);
  if (*info != 0)
    return;

  /* Sort eigenvalues in ascending order (bubble sort for small n) */
  for (int i = 0; i < *n - 1; i++) {
    for (int j = 0; j < *n - i - 1; j++) {
      if (d[j] > d[j + 1]) {
        /* Swap eigenvalues */
        float temp = d[j];
        d[j] = d[j + 1];
        d[j + 1] = temp;

        /* Swap eigenvectors if computed */
        if (*jobz == 'V') {
          for (int k = 0; k < *n; k++) {
            float tempv = z[k + j * (*ldz)];
            z[k + j * (*ldz)] = z[k + (j + 1) * (*ldz)];
            z[k + (j + 1) * (*ldz)] = tempv;
          }
        }
      }
    }
  }
}

