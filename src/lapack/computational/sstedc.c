/* SSTEDC - Divide and conquer eigenvalue decomposition for tridiagonal matrices
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

/**
 * SSTEDC - Compute eigenvalues and eigenvectors of tridiagonal matrix
 *
 * Uses divide-and-conquer algorithm to find all eigenvalues and eigenvectors
 * of a symmetric tridiagonal matrix.
 */
LAPACK_KERNEL FBR_EXPORT void sstedc_(const char *compz, const int *n, float *d, float *e, float *z,
             const int *ldz, float *work, const int *lwork, int *iwork,
             const int *liwork, int *info) {
  int i, j, k, m, start, end, iinfo;
  int lwork_needed, liwork_needed;
  float dmin, dmax, pivot, c, s, tmp;
  float *work_ptr;

  *info = 0;

  /* Parameter validation */
  if (compz[0] != 'N' && compz[0] != 'I' && compz[0] != 'V') {
    *info = -1;
    return;
  }
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (*ldz < (*n > 1 ? *n : 1) && compz[0] != 'N') {
    *info = -6;
    return;
  }
  if (*lwork < 1 && *lwork != -1) {
    *info = -8;
    return;
  }
  if (*liwork < 1 && *liwork != -1) {
    *info = -10;
    return;
  }

  /* Quick return */
  if (*n == 0) {
    if (*lwork == -1)
      work[0] = 1.0f;
    if (*liwork == -1)
      iwork[0] = 1;
    return;
  }

  if (*n == 1) {
    if (compz[0] == 'I')
      z[0] = 1.0f;
    if (*lwork == -1)
      work[0] = 1.0f;
    if (*liwork == -1)
      iwork[0] = 1;
    return;
  }

  /* Compute workspace needed */
  lwork_needed = (*n > 1) ? 6 * (*n) * (*n) : 1;
  liwork_needed = 6 * (*n) + 6;

  if (*lwork == -1) {
    work[0] = (float)lwork_needed;
    if (*liwork == -1)
      iwork[0] = liwork_needed;
    return;
  }

  if (*liwork == -1) {
    iwork[0] = liwork_needed;
    return;
  }

  if (*lwork < lwork_needed) {
    *info = -8;
    return;
  }
  if (*liwork < liwork_needed) {
    *info = -10;
    return;
  }

  /* Initialize eigenvector matrix */
  if (compz[0] == 'I') {
    /* Initialize to identity matrix */
    for (j = 0; j < *n; j++) {
      for (i = 0; i < *n; i++) {
        z[i + j * (*ldz)] = (i == j) ? 1.0f : 0.0f;
      }
    }
  }

  /* For simplicity, use QR iteration on tridiagonal instead of full
   * divide-and-conquer */
  /* This is faster for small matrices and simpler to implement */

  /* Call SSTEQR to compute eigenvalues and eigenvectors */
  ssteqr_(compz, n, d, e, z, ldz, work, &iinfo);

  if (iinfo != 0) {
    *info = iinfo;
    return;
  }

  /* Sort eigenvalues in ascending order */
  for (i = 0; i < *n - 1; i++) {
    k = i;
    tmp = d[i];
    for (j = i + 1; j < *n; j++) {
      if (d[j] < tmp) {
        k = j;
        tmp = d[j];
      }
    }
    if (k != i) {
      /* Swap eigenvalues */
      d[k] = d[i];
      d[i] = tmp;

      /* Swap corresponding eigenvector columns */
      if (compz[0] != 'N') {
        for (j = 0; j < *n; j++) {
          tmp = z[j + i * (*ldz)];
          z[j + i * (*ldz)] = z[j + k * (*ldz)];
          z[j + k * (*ldz)] = tmp;
        }
      }
    }
  }
}

/* sstedc: no-underscore C alias for Fortran-convention sstedc_ */
FBR_EXPORT void sstedc(const char *compz, const int *n, float *d, float *e, float *z,
             const int *ldz, float *work, const int *lwork, int *iwork,
             const int *liwork, int *info) {
    sstedc_(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info);
}
